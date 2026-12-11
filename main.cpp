#include <chrono>
#include <ctime>
#include <iostream>
#include <string>
#include <type_traits>
#include <utility>
#include <sched.h>
#include "NTRU.h"
#include "NoiseModel.h"
#ifdef ENABLE_PROFILE
#include "ProfileReport.h"
#endif
#ifdef RUN_TESTS
#include "Tests.h"
#endif

#ifndef BENCH_ITERS
#define BENCH_ITERS 1
#endif
const int iter = BENCH_ITERS;   // timed bootstraps per BOOTSTRAP run (cmake -DBENCH_ITERS=)

#ifndef FAIL_TRIALS
#define FAIL_TRIALS 100
#endif

// P3-C: message bits k (cmake -DMSG_BITS=k). 1 = the binary NAND experiments; k >= 2 = lookup
// tables on Z_p, p = 2^k, with a padding bit
#ifndef MSG_BITS
#define MSG_BITS 1
#endif
const uint64_t MSG_P = uint64_t(1) << MSG_BITS;

// P3-A: two keys (cmake -DTWO_KEY=ON); sigma_e of the switching key (0 = the largest one that
// keeps the predicted p_fail at the target: 2^-64, or with P_FAIL_CLAIM=c 2^(c-2), a fixed 2-bit
// margin below the claim (R4-1))
#ifndef TWO_KEY_SIGMA
#define TWO_KEY_SIGMA 0
#endif
#ifdef P_FAIL_CLAIM
const double TWO_KEY_TARGET = static_cast<double>(P_FAIL_CLAIM) - 2.0;
#else
const double TWO_KEY_TARGET = -64.0;
#endif
// R4-4 (design_presets 2.7): the next bootstrap reads sums of kappa LUT outputs (sum of w^2 = kappa); the predicted
// p_fail, its warning, the claim lines and the automatic sigma_e use kappa
#ifdef LUT_KAPPA
const double LUT_KAPPA_V = static_cast<double>(LUT_KAPPA);   // R4-4: cmake -DLUT_KAPPA=k
#else
const double LUT_KAPPA_V = 1.0;
#endif
// R4-4 (design_presets 4.2): the floor sigma_e >= sigma_min = max(1, q/2^b) of the F -> f_s switch
#ifdef TWO_KEY_QSIGMA_BITS
const unsigned QSIGMA_BITS = TWO_KEY_QSIGMA_BITS;              // R4-4: cmake -DTWO_KEY_QSIGMA_BITS=b
#else
const unsigned QSIGMA_BITS = 0;                                // unset: the floor is sigma_e >= 1
#endif
const char* BOLD_CYAN  = "\033[1;36m";
const char* BOLD_WHITE = "\033[1;37m";
const char* BR_YELLOW  = "\033[93m";
const char* GREEN      = "\033[32m";
const char* RED        = "\033[91m";
const char* YELLOW     = "\033[33m";
const char* RESET      = "\033[0m";
const char* LINE       = "--------------------------------------------------";


//---------------------------
//   R4-0: bit-identity support
//---------------------------

// FIXED_SEED builds say so in every report
void print_seed_warning()
{
#ifdef NTRU_FIXED_SEED
    printf("  %sFIXED_SEED=%s: reproducible keys, for bit-identity checks only, never for real keys%s\n",
           RED, NTRU_SEED_STRING(NTRU_FIXED_SEED), RESET);
#endif
}

// Machine-readable lines "BITID <name> <value>" (scripts/bitid.sh compares them between trees):
// one value per line, doubles with %.17g so that any change of a model number, a size or a
// statistic shows. Names and values contain no spaces. They are collected while the experiment
// runs and printed together at its end, after the human-readable report.
std::vector<std::string> bitid_lines;
void bitid_s(const std::string& name, const std::string& v) { bitid_lines.push_back("BITID " + name + " " + v); }
void bitid_u(const std::string& name, uint64_t v) { bitid_s(name, std::to_string(v)); }
void bitid_f(const std::string& name, double v)
{
    char buf[40];
    snprintf(buf, sizeof(buf), "%.17g", v);
    bitid_s(name, buf);
}
void print_bitid_lines()
{
    for( const auto& l : bitid_lines ) printf("%s\n", l.c_str());
    bitid_lines.clear();
}
void bitid_stats(const std::string& prefix, const NoiseStats& s)
{
    bitid_u(prefix + ".count", s.count());
    bitid_f(prefix + ".mean", s.mean());
    bitid_f(prefix + ".rms", s.rms());
    bitid_f(prefix + ".max", s.max_abs());
}

// CIPHERTEXT_HASH of a bootstrapped ciphertext (and its BITID line); returns the hash
uint64_t print_ciphertext_hash(const Poly& bs)
{
    CoeffHash hash;
    hash.add(bs);
    printf("CIPHERTEXT_HASH %016llx\n", static_cast<unsigned long long>(hash.h));
    char hex[17];
    snprintf(hex, sizeof(hex), "%016llx", static_cast<unsigned long long>(hash.h));
    bitid_s("ciphertext_hash", hex);
    return hash.h;
}


//---------------------------
//   R4-5: threads (report lines and timing only: nothing here enters a BITID, CIPHERTEXT_HASH or
//   FAILURE_HASH line, which must not depend on the thread count, the schedule or timing)
//---------------------------

// CPU time of the whole process so far (all threads, including the time OpenMP threads spin while
// they wait), in microseconds
double process_cpu_us()
{
    timespec ts{};
    clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts);
    return static_cast<double>(ts.tv_sec)*1e6 + static_cast<double>(ts.tv_nsec)*1e-3;
}

std::string env_or(const char* name, const char* fallback)
{
    const char* v = std::getenv(name);
    return (v && *v) ? std::string(name) + "=" + v : std::string(name) + " " + fallback;
}

std::string mib(size_t bytes)
{
    char buf[32];
    snprintf(buf, sizeof(buf), "%.2f MiB", static_cast<double>(bytes)/(1024.0*1024.0));
    return buf;
}

// The "threads:" lines of the BOOTSTRAP and FAILURE_PROBABILITY reports: the thread count of this
// run's bootstraps and where it came from, the schedule, how the stages are divided, the OpenMP
// placement and wait-policy variables, the CPUs the team may run on (R4-2: the union of its threads'
// affinity masks, par::team_cpus; not the main thread's mask, which OMP_PROC_BIND narrows to one
// place), and the memory of the bootstrap context.
// The context is sized here (prepare_context), so the bootstraps that follow allocate nothing.
void print_threads_report(AmortizedScheme& scheme)
{
    BootContext& ctx = scheme.context();
    scheme.prepare_context(ctx);
    const par::ThreadDefaults d = par::thread_defaults();
    const int T = ctx.team();
    std::string from = (ctx.threads==d.threads) ? d.threads_from : "set by the program";
    // OpenMP may give a region fewer threads than T (OMP_THREAD_LIMIT, OMP_DYNAMIC): the stages then
    // deal their work over the actual team (rule R7). The line says so, and the warning below counts
    // the actual team.
    const int team = par::probe_team(T);
    if( team!=T ) {
        from += "; OpenMP gives a region of " + std::to_string(T) + " threads a team of " + std::to_string(team) + " here ("
              + env_or("OMP_THREAD_LIMIT", "unset") + ", " + env_or("OMP_DYNAMIC", "unset") + "): the work is dealt over the actual team";
    }

    std::string layers;
#if defined(LEGACY_BOOTSTRAP)
    layers = T>1 ? "the original blind rotation stays serial; the external key switch in " + std::to_string(ctx.ks_owners()) + " index ranges"
                 : "serial";
#else
    if( T<=1 ) {
  #if defined(BLIND_ROTATION_P2)
        layers = "one owner: every P2 layer runs whole classes (the serial loop)";
  #else
        layers = "one owner: every stage runs its rows in order (the serial loop)";
  #endif
    } else {
        const bool dyn = ctx.sched==par::Sched::Dynamic;
  #if defined(BLIND_ROTATION_P2)
        std::string pc, sp;
        for( const auto* p : scheme.p2_plans(ctx) ) {
            pc += (pc.empty() ? "" : "/") + std::to_string(p->pieces.size());
            sp += (sp.empty() ? "" : "/") + std::to_string(p->seams);
        }
        layers = "P2 layers in " + std::to_string(ctx.owners()) + " owners (" + (dyn ? "4 per thread, dealt one at a time" : "one per thread")
               + "): pieces per layer " + pc + ", split " + sp + "; ";
  #endif
        layers += std::string("rows ") + (dyn ? "in chunks of " + std::to_string(par::kRowChunk) + " dealt one at a time" : "in one range per thread")
                + "; external key switch in " + std::to_string(ctx.ks_owners()) + " index ranges";
    }
#endif
    if( T<=1 ) {
        // the schedule does not matter for one thread (only mentioned when the variable is set)
        const bool set = std::getenv("NTRU_THREAD_SCHED") && *std::getenv("NTRU_THREAD_SCHED");
        printf("  threads: 1 (%s%s%s): %s\n", from.c_str(), set ? "; " : "", set ? d.sched_from.c_str() : "", layers.c_str());
    } else {
        printf("  threads: %d (%s), schedule %s (%s): %s\n", T, from.c_str(), par::sched_name(ctx.sched), d.sched_from.c_str(), layers.c_str());
    }

    const int cpus = par::team_cpus(T);
    const size_t wn = std::max<size_t>(1, ctx.ws.size());
    printf("    %s, %s, %s, affinity %d CPU%s; context: workspaces %zu x %s, arrays %s, seams %s\n",
           env_or("OMP_PROC_BIND", "unset").c_str(), env_or("OMP_PLACES", "unset").c_str(), env_or("OMP_WAIT_POLICY", "unset").c_str(),
           cpus, cpus==1 ? "" : "s",
           ctx.ws.size(), mib(ctx.workspace_bytes()/wn).c_str(), mib(ctx.array_bytes()).c_str(), mib(ctx.seam_bytes()).c_str());
    if( cpus>0 && team>cpus ) {
        printf("  %sWARNING: %d threads on %d CPU%s: oversubscribed threads are slow (try OMP_WAIT_POLICY=passive, or fewer threads)%s\n",
               RED, team, cpus, cpus==1 ? "" : "s", RESET);
    }
}


//---------------------------
//   R4-3 (Stack A): the P2 schedule in the reports (spec S4 3.I). Schedule builds only (P2_SCHEDULE or
//   ACC_DROP_BITS set): for today's layout every report line, BITID line and size stays as it was.
//---------------------------

// the K_0 form of this build's keys: P2_DERIVE_K0 derives K_0 of the exact K = 4 layers only (Schedule::encv)
#ifdef P2_DERIVE_K0
constexpr bool P2_K0_DERIVED = true;
#else
constexpr bool P2_K0_DERIVED = false;
#endif

bool is_exact_gadget(const helper::Gadget& g) { return g.kind==helper::Gadget::EXACT && g.drop==0; }

// whether this build's keys of layer s (gadget g) derive K_0: the rule of p2::Schedule::encv and of the keys
bool layer_k0_derived(const p2::LayerShape& s, const helper::Gadget& g)
{
    return P2_K0_DERIVED && !s.tail && s.K==4 && is_exact_gadget(g);
}

// the MAC path of a step for the "P2 layers:" line: "blocks IFMA52 TWO_Q" (the block set's arithmetic and the forward
// mode of the digit rows it reads)
std::string mac_step_text(const char* blocks, const kern::MacStep& st)
{
    return helper::str_cat({ blocks, " ", kern::name(st.set->arith), " ", kern::name(st.fwd) });
}

// why a step of layer type l runs the reference body although its gadget is exact: the plan's step of that type is the
// reference body, or the gadget has more digits than the step's bounds were checked for (they grow with D)
std::string reference_reason(const AccRing& ring, kern::MacLayer l, size_t L)
{
    if( !ring.mac || !ring.mac->blocked(l) ) return helper::str_cat({ "the plan runs ", kern::name(l), " on the reference body" });
    return helper::str_cat({ "L = ", std::to_string(L), " > D = ", std::to_string(ring.mac->at(l).D), " of the plan's ",
                             kern::name(l), " step" });
}

// R4-3b: why a one-hot layer runs the reference body under the ring's plan (p2_blocked_rule, the S4b rule): an exact K = 4
// layer within its type's D takes its type's step (reference_reason); every other layer its shape's step, whose reason the
// plan gives (a bound that fails for every block set and mode, a block the table does not hold, ...)
std::string p2_reference_reason(const AccRing& ring, const p2::LayerShape& sh, const helper::Gadget& g, bool derived)
{
    if( !ring.mac ) return "no MAC plan";
    const kern::MacLayer l = kern::MacPlan::p2(sh.first, derived);
    if( is_exact_gadget(g) && sh.K==4 && g.L>=1 && g.L<=ring.mac->at(l).D ) return reference_reason(ring, l, g.L);
    const kern::P2Shape p = p2_mac_shape(sh, g, derived);
    const kern::MacStep* st = ring.mac->shape_step(p);
    if( !st ) return helper::str_cat({ "the plan has no step for ", kern::name(p) });
    return st->why;
}

// The "P2 layers:" line (spec S4 3.I, recheck A6): per layer of a schedule build, what it runs under the build's kernel
// plan, as the dispatch decides it (AccRing::p2_blocked = p2_blocked_rule for a one-hot layer, the single steps of
// cmux_layer_ntt for the tail). R4-3b: exact K = 4 layers whose L fits their type's step run S3b's blocks, every other
// one-hot layer (K = 8, approximate gadgets) the blocks of its own shape's step, each where the plan's bounds allow (else
// the plan's reason); an approximate tail runs the reference body (the single blocks take exact gadgets). Empty for today's
// layout and for hexl (every layer runs the reference body there). A report line, not a BITID line.
std::string p2_layers_line(const AmortizedScheme& scheme)
{
#if defined(BLIND_ROTATION_P2)
    const p2::Schedule& sched = scheme.p2_schedule();
    if( sched.is_default || scheme.kernel_plan().resolved==kern::Backend::HEXL ) return "";
    std::string s;
    for( size_t m=0; m<sched.layers.size(); m++ ) {
        const p2::LayerShape& sh = sched.layers[m];
        const AccRing ring = scheme.layer_ring(m);
        const helper::Gadget& g = *ring.g;
        const bool exact = is_exact_gadget(g);
        if( m ) s += "; ";
        s += std::to_string(m);
        if( sh.tail ) {
            // cmux_layer_ntt: the CMux steps take single blocks for an exact gadget with L <= the step's D; the ksk_aut
            // steps (gadget_aut, always exact: critique F4) likewise, each on its own
            const helper::Gadget& ga = ring.aut_gadget();
            const kern::MacStep* sa = ring.mac && exact ? ring.blocked(kern::MacLayer::SINGLE_ADD, g.L) : nullptr;
            const kern::MacStep* sn = ring.mac && is_exact_gadget(ga) ? ring.blocked(kern::MacLayer::SINGLE_NONE, ga.L) : nullptr;
            s += " CMux tail ";
            if( sa )         s += mac_step_text("single blocks", *sa);
            else if( exact ) s += helper::str_cat({ "reference body (", reference_reason(ring, kern::MacLayer::SINGLE_ADD, g.L), ")" });
            else             s += "reference body (approximate gadget: the single blocks take exact gadgets)";
            s += ", its ksk_aut steps ";
            s += sn ? mac_step_text("single blocks", *sn) : std::string("reference body");
            continue;
        }
        const bool derived = layer_k0_derived(sh, g);
        s += " ";
        if( const kern::MacStep* st = ring.p2_blocked(sh, g, derived) ) {
            s += mac_step_text("blocks", *st);
        } else {
            s += helper::str_cat({ "reference body (", p2_reference_reason(ring, sh, g, derived), ")" });
        }
    }
    return s;
#else
    (void)scheme;
    return "";
#endif
}

// R4-2: the "kernels:" line of the BOOTSTRAP and FAILURE_PROBABILITY reports (the TEST banner prints the
// same line): requested and resolved back end and where the request came from, CPU flags, HEXL_DISABLE_*,
// NTT engine and forward mode, the inverse reductions, the MAC path and every bound verdict. A report
// line, never a BITID line: no BITID, CIPHERTEXT_HASH or FAILURE_HASH line depends on the back end.
// R4-3: a schedule build under a back end other than hexl adds the "P2 layers:" line (p2_layers_line).
void print_kernels_report(const AmortizedScheme& scheme)
{
#if defined(LEGACY_BOOTSTRAP)
    const char* note = " | LEGACY_BOOTSTRAP: the original blind rotation runs HEXL and helper.h; no kernel is used";
#else
    const char* note = "";
#endif
    printf("  kernels: %s%s\n", scheme.kernel_plan().line().c_str(), note);
    const std::string layers = p2_layers_line(scheme);
    if( !layers.empty() ) printf("  P2 layers: %s\n", layers.c_str());
}


//---------------------------
//   Bootstrapping (native)
//---------------------------

void benchmark_native_bootstrapping()
{
    printf("\n\n%s%s%s\n", BOLD_CYAN, "Start Native Bootstrapping", RESET);

    NativeScheme scheme;
    uint64_t delta_q   = (q+2) / 4;
    uint64_t delta_Q   = (Q+2) / 4;
    uint64_t delta_evk = (5*q+4) / 8;

    Timer timer("Total");

    printf("\n%s%s%s\n", BR_YELLOW, "Key Generation ...", RESET);

    auto t0 = timer.GetElapsedMicroseconds();
    scheme.gen_sk_key();
    scheme.gen_evk_key(delta_evk);
    scheme.gen_gadget_matrix(native_bq, native_bQ, 0, 0);
    scheme.gen_bs_key(delta_Q);
    scheme.gen_ks_key();
    auto t1 = timer.GetElapsedMicroseconds();

    print_seed_warning();
    printf("  Base scheme: n=%lu, q=%lu\n", n, q);
    scheme.get_sk().print("  > f ");
    scheme.get_sk_inv().print("  > f'");
    printf("  Accumulator scheme: N=%lu, Q=%lu\n", N, Q);
    scheme.get_acc_sk().print("  > f_bs ");
    scheme.get_acc_inv().print("  > f'_bs");

    printf("\n%s%s%s\n", BR_YELLOW, "Sampling ...", RESET);

    Poly pt_a = generate_random_binary(n, q);
    Poly pt_b = generate_random_binary(n, q);

    Poly gt(n, q);
    for( size_t i=0; i<n; i++ ) gt[i] = (pt_a[i]+pt_b[i])<2 ? 1 : 0;

    auto t2 = timer.GetElapsedMicroseconds();
    auto ct_a  = scheme.encrypt(pt_a, delta_q);
    auto ct_b  = scheme.encrypt(pt_b, delta_q);

    auto t3 = timer.GetElapsedMicroseconds();
    auto out = scheme.nand(ct_a, ct_b);
    auto t4 = timer.GetElapsedMicroseconds();

    printf("\n%s%s%d%s%s\n", BR_YELLOW, "Bootstrapping (iteration: ", iter, ") ...", RESET);

    Poly bs(n, q);

#ifdef ENABLE_PROFILE
    scheme.reset_ep_count();
    prof::reset();
#endif

    std::vector<double> t_iter;
    auto t5 = timer.GetElapsedMicroseconds();
    for( size_t i=0; i<iter; i++ ) {
        auto s = timer.GetElapsedMicroseconds();
        bs = scheme.bootstrapping(out);
        t_iter.push_back(static_cast<double>(timer.GetElapsedMicroseconds()-s));
    }
    auto t6 = timer.GetElapsedMicroseconds();
    print_ciphertext_hash(bs);

    auto f   = scheme.get_sk();
    auto res = poly_mul(bs, f, n, q);
    for( size_t i=0; i<res.size(); i++ ) {
        res[i] = ((4*res[i] + q/2) / q ) % 2;
    }

    bool is_passed = equal(gt, res);
    double t_keygen  = (double)(t1-t0);
    double t_encrypt = (double)(t3-t2)/2.0;
    double t_he_nand = (double)(t4-t3);
    double t_bs      = (double)(t6-t5);

    printf("\n%s%s%s\n", BOLD_CYAN, LINE, RESET);
    printf("%s%-20s | %-12s | %-12s%s\n", BOLD_WHITE, "Operation", "Time (us)", "Time (ms)", RESET);
    printf("%s%s%s\n", BOLD_CYAN, LINE, RESET);

    printf("%s%-20s%s | %12.2f | %12.4f\n", YELLOW, "KeyGen", RESET, t_keygen, t_keygen/1000.0);
    printf("%s%-20s%s | %12.2f | %12.4f\n", YELLOW, "Encrypt", RESET, t_encrypt, t_encrypt/1000.0);
    printf("%s%-20s%s | %12.2f | %12.4f\n", YELLOW, "Hom. NAND", RESET, t_he_nand, t_he_nand/1000.0);

    printf("%s%s (n=%d):%s\n", BOLD_WHITE, "Bootstrap", iter, RESET);
    printf("  %-18s | %12.2f | %12.4f\n", "Latency", t_bs/iter, (t_bs/iter)/1000.0);
    printf("  %-18s | %12.2f | %12.4f\n", "Amortized", t_bs/(n*iter), (t_bs/(n*iter))/1000.0);
    if( iter>1 ) {
        double m1 = 0, m2 = 0, lo = t_iter[0], hi = t_iter[0];
        for( double t : t_iter ) { m1 += t; m2 += t*t; lo = std::min(lo, t); hi = std::max(hi, t); }
        m1 /= iter;
        const double sd = std::sqrt(std::max(0.0, m2/iter - m1*m1));
        printf("  %-18s | %12.2f | %12.4f   (std %.4f ms, min %.4f, max %.4f over %d runs)\n", "Amortized (stats)",
               m1/n, m1/n/1000.0, sd/n/1000.0, lo/n/1000.0, hi/n/1000.0, iter);
    }

#ifdef ENABLE_PROFILE
    uint64_t ep_total = scheme.get_ep_count()       / iter;
    uint64_t ep_sign  = scheme.get_ep_count_sign()  / iter;
    uint64_t ep_mpmul = scheme.get_ep_count_mpmul() / iter;
    uint64_t ep_aut   = scheme.get_ep_count_aut()   / iter;
    uint64_t ep_ks    = scheme.get_ep_count_ks()    / iter;
    printf("%s%s:%s\n", BOLD_WHITE, "External Products (\u5916\u7a4d)", RESET);
    printf("  %-18s | %12lu\n", "Total / bootstrap", ep_total);
    if( ep_sign )  printf("  %-18s | %12lu\n", "  - sign_rotate (l_Q)", ep_sign);
    if( ep_mpmul ) printf("  %-18s | %12lu\n", "  - mpmul (l_Q)", ep_mpmul);
    if( ep_aut )   printf("  %-18s | %12lu\n", "  - autKeySwitch (l_aut)", ep_aut);
    if( ep_ks )    printf("  %-18s | %12lu\n", "  - keySwitch (l_q)", ep_ks);
    printf("  %-18s | %12.4f\n", "Amortized / slot", (double)ep_total/(double)n);
    prof::print_report(t_bs, static_cast<double>(n*iter),
                       static_cast<double>(scheme.get_ep_count()-scheme.get_ep_count_ks()), N, Q, n, q);
#endif

    printf("%s%s%s\n", BOLD_CYAN, LINE, RESET);
    printf("%s%-20s%s : %s%s%s\n", BOLD_WHITE, "Verification", RESET, is_passed ? GREEN : RED, is_passed ? "✔ PASS" : "✘ FAIL", RESET);
    printf("%s%s%s\n", BOLD_CYAN, LINE, RESET);
    bitid_u("verification", is_passed ? 1 : 0);
}


// ksk_aut is needed by the 1-bit blind rotation, and by P2 only for an odd last 1-bit layer. R4-3: with P2 keys,
// gen_amortized_keys() decides after the schedule is set (p2_has_last(): the schedule's 1-bit tail), so this value
// matters only without them (P0, LEGACY)
bool needs_ksk_aut(const AmortizedScheme& scheme) {
#if defined(BLIND_ROTATION_P2)
    return scheme.p2_has_last();
#else
    (void)scheme;
    return true;
#endif
}


// this build's output variance E_out: the P2 model, or the corrected one (P0 and the original path)
double model_E_out(const noise::Budget& b)
{
#if defined(BLIND_ROTATION_P2)
    return b.E_p2;
#else
    return b.E_corrected;
#endif
}

// this build's p_fail formula at output variance E_out (the report's "predicted p_fail"): NAND,
// or a LUT output read alone by the next bootstrap; with the two-key switch of the model. R4-4: a LUT
// output read in a sum of kappa outputs (LUT_KAPPA_V; NAND ignores kappa)
double model_log2_pfail(const noise::Budget& b, double E_out, double kappa = 1.0)
{
#if MSG_BITS > 1
    return noise::log2_pfail_lut(b, E_out, q, kappa);
#else
    (void)kappa;
    return noise::log2_pfail_nand(b, E_out, q);
#endif
}

// R4-1: this build's p_fail with the two-key switch at its floor sigma_e = 1
double model_log2_pfail_sigma1(const noise::Budget& b, double E_out, double kappa = 1.0)
{
    noise::Budget t = b;
    t.V_2k = noise::two_key_variance(n, 1.0, q);
    return model_log2_pfail(t, E_out, kappa);
}

// R4-3 (spec S4 3.H, 3.I): a P2 schedule's per-layer terms in schedule order (include/NoiseModel.h): units 2^k (6 for a
// 2-bit layer with K_0 derived, 1 for the tail), gamma2 summed over the layer gadget's kept widths, the dropped bits W of
// an approximate gadget. build_model passes them to budget(); the report and the BITID lines print them per layer.
std::vector<noise::LayerTerm> schedule_layer_terms(const p2::Schedule& sched)
{
    std::vector<noise::LayerTerm> out;
    for( const p2::LayerShape& s : sched.layers ) {
        const helper::Gadget& g = sched.gadgets.at(s.gadget);
        noise::LayerTerm t;
        t.k = s.k;
        t.units = noise::layer_units(s.k, P2_K0_DERIVED && s.k==2);
        t.gsum = noise::gadget_gamma2_sum(g);
        t.drop = g.kind==helper::Gadget::APPROX_ACC ? static_cast<uint32_t>(g.drop) : 0;
        out.push_back(t);
    }
    return out;
}

// R4-3: one layer's noise per key coefficient, before (q/Q)^2: its digit part and the dropped part of an approximate
// gadget (noise::layer_noise), with the inputs build_model gives budget(): N, the key noise s2 and fv = 4 p^2 v (v the
// variance of f', ModelInputs' default). R4-4: s2 is the scheme's noise, as build_model's in.s2
void layer_noise_of(const AmortizedScheme& scheme, const noise::LayerTerm& t, double& digit, double& dropped)
{
    const noise::ModelInputs in{};
    const double p = static_cast<double>(scheme.message_modulus());
    noise::layer_noise(t, static_cast<double>(N), scheme.acc_noise_variance(), 4.0*p*p*in.v, digit, dropped);
}

// model of this build: P2 or the corrected one, with the message modulus and the two-key switch.
// R4-0: the one place that fills the noise-model inputs (noise::ModelInputs) of a build.
noise::Budget build_model(AmortizedScheme& scheme, double* E_build=nullptr)
{
    noise::ModelInputs in;
    in.n = n;  in.q = q;  in.N = N;  in.Q = Q;  in.h = hamming;  in.lpos = l_pos;
    in.gQ = &scheme.gadget_Q;  in.gAut = &scheme.gadget_aut;  in.gq = &scheme.gadget_q;
    in.s2 = scheme.acc_noise_variance();   // R4-4: the scheme's noise (the build's acc_noise unless set_acc_noise())
    in.p_msg = scheme.message_modulus();
    if( scheme.ks_raised() ) in.q_ks = scheme.ks_modulus();   // R4-1: the key switch at Q'
    // R4-3 (spec S4 3.H, 3.I): a P2 schedule's bracket per layer (P2_SCHEDULE / ACC_DROP_BITS builds). Today's layout keeps
    // layers = nullptr: today's arithmetic, so every default model line stays as it was.
    std::vector<noise::LayerTerm> layers;
    const p2::Schedule& sched = scheme.p2_schedule();
    if( !sched.is_default ) {
        layers = schedule_layer_terms(sched);
        in.layers = &layers;
        in.layers_tail = sched.has_tail();
    }
    auto b = noise::budget(in);
    if( scheme.two_key() && scheme.two_key_sigma()>0 ) {
        b.V_2k = noise::two_key_variance(n, scheme.two_key_sigma(), q);
    }
    if( E_build ) *E_build = model_E_out(b);
    return b;
}

// keygen steps shared by every experiment: message modulus, two-key mode and (R4-1) the raised
// key-switch modulus, before gen_sk_key()
void pre_keygen(AmortizedScheme& scheme)
{
    scheme.set_message_modulus(MSG_P);
    scheme.set_acc_noise(acc_noise);   // R4-4 (plan 3.8): the build's noise, checked by gen_sk_key() against 2p^2
#ifdef TWO_KEY
    scheme.set_two_key(true);
#endif
    if( ks_qbits!=0 ) {   // R4-1: cmake -DKS_QBITS=b (CMake checks b and TWO_KEY)
        const uint64_t mod = ks_mod_for_bits(static_cast<int>(ks_qbits));
        if( !mod ) throw std::runtime_error("KS_QBITS=" + std::to_string(ks_qbits) + " is not in 22..30");
        scheme.set_ks_modulus(mod);
    }
}

// R4-4: ", kappa = k" when this LUT build reads sums of kappa outputs (LUT_KAPPA), else empty
std::string kappa_clause()
{
    if( MSG_BITS<=1 || LUT_KAPPA_V==1.0 ) return "";
    char buf[48];
    snprintf(buf, sizeof(buf), ", kappa = %g", LUT_KAPPA_V);
    return buf;
}

// R4-1: what chose sigma_e of the two-key switch (report wording)
std::string two_key_sigma_source()
{
    if( TWO_KEY_SIGMA>0 ) return "set with TWO_KEY_SIGMA";
#ifdef P_FAIL_CLAIM
    return "largest within 2^" + std::to_string(P_FAIL_CLAIM-2) + " = P_FAIL_CLAIM - 2" + kappa_clause();
#else
    return "largest within the p_fail target" + kappa_clause();
#endif
}

// P3-A: the F -> f_s switching key, after gen_gadget_matrix(); sigma_e set or chosen from the model. R4-4: the
// automatic sigma_e targets a sum of kappa outputs (LUT_KAPPA), and either one must reach the floor sigma_min =
// max(1, q/2^b) (TWO_KEY_QSIGMA_BITS=b; without it the floor is 1, as before)
void setup_two_key(AmortizedScheme& scheme)
{
#ifdef TWO_KEY
    double E_build = 0;
    auto b = build_model(scheme, &E_build);
    const auto choice = noise::choose_two_key_sigma(b, E_build, n, q, TWO_KEY_TARGET, MSG_BITS>1, LUT_KAPPA_V,
                                                    TWO_KEY_SIGMA, QSIGMA_BITS);
    if( !choice.ok ) {
        char floor_txt[160];
        snprintf(floor_txt, sizeof(floor_txt), "the floor sigma_min = max(1, q/2^%u) = %.2f (TWO_KEY_QSIGMA_BITS=%u)",
                 QSIGMA_BITS, choice.sigma_min, QSIGMA_BITS);
        if( TWO_KEY_SIGMA>0 ) {
            char buf[256];
            snprintf(buf, sizeof(buf), "TWO_KEY: TWO_KEY_SIGMA=%g is below %s", static_cast<double>(TWO_KEY_SIGMA), floor_txt);
            throw std::runtime_error(buf);
        }
#ifdef P_FAIL_CLAIM
        const std::string target = "2^" + std::to_string(P_FAIL_CLAIM-2) + " (P_FAIL_CLAIM=" + std::to_string(P_FAIL_CLAIM)
                                 + " minus the 2-bit margin)";
#else
        const std::string target = "2^-64";
#endif
        if( !(choice.sigma_auto>=1.0) ) {
            // a sigma_e near 0 would give the noiseless ratio F / f_s the design forbids: refuse (no floor can help)
            char not_cause[128];
            snprintf(not_cause, sizeof(not_cause), "; the floor sigma_min = %.2f (TWO_KEY_QSIGMA_BITS=%u) is not the cause",
                     choice.sigma_min, QSIGMA_BITS);
            throw std::runtime_error("TWO_KEY: this parameter set leaves no room for the switch noise at p_fail " + target +
                                     " (sigma_e < 1); use a set with more room (e.g. -DACC_PARAM=VAR8) or set "
                                     "-DTWO_KEY_SIGMA explicitly" + (QSIGMA_BITS ? std::string(not_cause) : std::string()));
        }
        char buf[160];
        snprintf(buf, sizeof(buf), "TWO_KEY: sigma_e = %.2f, the largest within p_fail ", choice.sigma_auto);
        // the floor sigma_min = max(1, q/2^b) falls as b grows: a larger TWO_KEY_QSIGMA_BITS is the remedy (R4-4 review)
        throw std::runtime_error(std::string(buf) + target + kappa_clause() + ", is below " + floor_txt + ": this configuration "
                                 "cannot meet the target at the floor sigma_min (the f_s estimate must be run there; design_presets "
                                 "4.2, 4.5); use a set with more room, a weaker claim or a larger TWO_KEY_QSIGMA_BITS (a lower "
                                 "floor q/2^b, whose f_s estimate must then pass)");
    }
    scheme.gen_two_key_ksk(choice.sigma);
#else
    (void)scheme;
#endif
}

// R4-3 (spec S4 3.I): the P2 schedule of this build (cmake -DP2_SCHEDULE / -DACC_DROP_BITS; include/Param.h), right after
// gen_gadget_matrix(): draws no random number; without either option nothing is called (today's layout, bit-identical)
void setup_p2_schedule(AmortizedScheme& scheme)
{
    if( *p2_schedule_spec || acc_drop_bits ) scheme.set_p2_schedule(p2_schedule_spec, acc_drop_bits);
}

// R4-0: the canonical key generation of the amortized experiments (BOOTSTRAP, FAILURE_PROBABILITY,
// MEMORY_CHECK): pre_keygen(), then the shared sequence gen_amortized_keys() (include/NTRU.h). The
// steps that draw random numbers keep their order, so a FIXED_SEED build reproduces the same keys.
void keygen_amortized(AmortizedScheme& scheme)
{
    pre_keygen(scheme);
    KeygenSteps steps;
    steps.two_key = setup_two_key;
#ifdef BLIND_ROTATION_P2
    steps.p2_keys = true;
    steps.p2_schedule = setup_p2_schedule;   // R4-3: before two_key (its sigma_e follows the schedule's model)
#endif
    steps.ksk_aut = needs_ksk_aut(scheme);   // R4-3: with P2 keys the schedule's tail decides instead (gen_amortized_keys)
    gen_amortized_keys(scheme, steps);
}


//---------------------------
//   Parameter report (doc: "measurement and reporting")
//---------------------------

// R4-4 (design_presets 4.4): the rejection sampling of the sparse key costs delta = -log2 p_acc bits of the
// key's security estimate (the record needs lambda0 - delta >= 128)
void print_rejection_delta()
{
    const double delta = sparse_key_delta_bits(n, hamming, size_t(1) << l_pos);
    printf("    rejection sampling of the sparse key (gen_sk_key): h=%lu, R_pos=2^%zu, p_acc=%.6g, delta = -log2 p_acc = %.4f bits "
           "(the record needs lambda0 - delta >= 128)\n", hamming, l_pos, std::exp2(-delta), delta);
}

// R4-4: the tag of an accumulator noise wider than 8, instance S5 (design_presets 3.2, 3.7). The preset pair of
// VAR16-VAR128 (its Q, no ACC_Q, with its own noise variance) is extrapolated from the DvW fit for that variance;
// any other (Q, variance) pair (ACC_Q, or an ACC_NOISE of another variance at the preset Q) is not covered by any
// estimate (R4-4 review: as CMake's S5 warning and noise_model.py's eval). VAR128's preset Q also carries its
// experimental clause. Empty up to variance 8. Never a security claim.
std::string acc_s5_tag(double variance)
{
    if( !(variance>8.0) ) return "";
#if !defined(ACC_Q_OVERRIDE) && (defined(ACC_PARAM_VAR16) || defined(ACC_PARAM_VAR32) || defined(ACC_PARAM_VAR64) \
                                 || defined(ACC_PARAM_VAR128))
    const bool preset_pair = variance==NoiseDist{ ACC_PRESET_NOISE }.variance();
#else
    const bool preset_pair = false;
#endif
    std::string tag = preset_pair ? " [S5: extrapolated, not estimated" : " [S5: not estimated";
#if !defined(ACC_Q_OVERRIDE) && defined(ACC_PARAM_VAR128)
    tag += "; VAR128 experimental: the LWE view of f' is at the edge (design_presets 3.2)";
#endif
    return tag + "]";
}

// R4-3 (spec S4 3.I): the "blind rotation:" line of a P2 schedule build and one line per layer (the rows of noise_model.py
// eval --schedule's table): the layer's bits and its shift w (source i of a residue class is row r + i w), its gadget with
// the transforms per source (1 INTT + the forward NTTs of its digit rows) and the operand rows of a MAC, its keys, and its
// noise per key coefficient before (q/Q)^2 (digit + dropped part; include/NoiseModel.h). The text is the schedule as given
// (ACC_DROP_BITS alone: today's layout spelled out); ACC_DROP_BITS=W is named when set.
void print_schedule_report(const AmortizedScheme& scheme)
{
    const p2::Schedule& sched = scheme.p2_schedule();
    std::string bits;
    for( const p2::LayerShape& s : sched.layers ) {
        if( !bits.empty() ) bits += "+";
        bits += std::to_string(s.k);
    }
    char drop[40] = "";
    if( acc_drop_bits ) snprintf(drop, sizeof(drop), ", ACC_DROP_BITS=%u", static_cast<unsigned>(acc_drop_bits));
    printf("  blind rotation: P2 schedule %s (%s bits, %s%s), %zu EncV / %zu rows per key coefficient%s\n", sched.text.c_str(),
           bits.c_str(), sched.has_tail() ? "a 1-bit tail" : "no 1-bit tail", drop, scheme.p2_encv_per_coeff(),
           sched.rows_per_coeff(P2_K0_DERIVED), P2_K0_DERIVED ? " (K_0 of the exact 2-bit layers not stored)" : "");
    const std::vector<noise::LayerTerm> terms = schedule_layer_terms(sched);
    for( size_t m=0; m<sched.layers.size(); m++ ) {
        const p2::LayerShape& s = sched.layers[m];
        const helper::Gadget& g = sched.gadgets.at(s.gadget);
        char where[96], keys[64], noise_txt[64];
        if( s.first )     snprintf(where, sizeof(where), "sign + gap bit 0");
        else if( s.tail ) snprintf(where, sizeof(where), "gap bit %u (CMux tail, w=%zu, ksk_aut)", s.bit_offset, s.shift());
        else              snprintf(where, sizeof(where), "gap bits %u-%u (w=%zu)", s.bit_offset, s.bit_offset + s.k - 1, s.shift());
        const bool derived = layer_k0_derived(s, g);
        if( s.tail ) snprintf(keys, sizeof(keys), "1 CMux key");
        else         snprintf(keys, sizeof(keys), "%u one-hot%s + %u merged", s.K - (derived ? 1u : 0u), derived ? " (K_0 derived)" : "",
                              s.first ? s.K - 2 : s.K - 1);
        double digit = 0, dropped = 0;
        layer_noise_of(scheme, terms[m], digit, dropped);
        if( terms[m].drop ) snprintf(noise_txt, sizeof(noise_txt), "%.4g (dropped %.4g)", digit + dropped, dropped);
        else                snprintf(noise_txt, sizeof(noise_txt), "%.4g", digit + dropped);
        printf("    layer %zu: k=%u %s, gadget %s (%zu transforms, %zu rows), %s, noise/coeff %s\n", m, s.k, where,
               helper::gadget_str(g).c_str(), 1 + g.fwd(), g.rows(), keys, noise_txt);
    }
}

// R4-3: the schedule's terms of the model, after noise::print: h x the sum over layers (E_layers, its dropped parts),
// E_ACC0 and E_ksaut (once, only with a 1-bit tail), all before (q/Q)^2 (noise_model.py eval prints the same line)
void print_schedule_terms(const AmortizedScheme& scheme, const noise::Budget& b)
{
    char ksaut[48];
    if( scheme.p2_schedule().has_tail() ) snprintf(ksaut, sizeof(ksaut), "%.4g (once)", b.E_ksaut);
    else                                  snprintf(ksaut, sizeof(ksaut), "0 (no tail)");
    printf("    P2 schedule terms (h x sum over layers, before (q/Q)^2): E_layers %.4g (dropped parts %.4g), E_ACC0 %.4g, E_ksaut %s\n",
           b.E_layers, b.E_dropped, b.E_acc0, ksaut);
}

// R4-3 (spec S4 3.O, design_stacka 7): the NTRU samples e/f_Q + g m under the accumulator key f_Q, h x rows per key
// coefficient plus the l_aut rows of ksk_aut with a 1-bit tail, against today's layout with this build's gadget_Q. The
// instance (N, Q, variance) is unchanged; whether the count matters is not settled here (no estimate).
void print_schedule_samples(const AmortizedScheme& scheme)
{
    const p2::Schedule& sched = scheme.p2_schedule();
    const p2::Schedule today = p2::Schedule::today(l_pos, scheme.gadget_Q);
    auto count = [&](const p2::Schedule& s, char* buf, size_t len) {
        const size_t rows = s.rows_per_coeff(P2_K0_DERIVED), aut = s.has_tail() ? scheme.l_aut : 0;
        const size_t total = static_cast<size_t>(hamming)*rows + aut;
        if( aut ) snprintf(buf, len, "%zu x %zu + %zu = %zu", static_cast<size_t>(hamming), rows, aut, total);
        else      snprintf(buf, len, "%zu x %zu = %zu", static_cast<size_t>(hamming), rows, total);
        return total;
    };
    char now[96], ref[96];
    const size_t a = count(sched, now, sizeof(now)), b = count(today, ref, sizeof(ref));
    printf("    accumulator ring (R4-3 schedule): NTRU samples e/f_Q + g m under one f_Q, h x rows per key coefficient%s = %s "
           "(today's layout with this gadget_Q: %s, %+.1f %%); the same instance (N, Q, variance); whether the count matters is "
           "not settled (no estimate)\n", (sched.has_tail() || today.has_tail()) ? " (+ the ksk_aut rows of a 1-bit tail)" : "",
           now, ref, 100.0*(static_cast<double>(a)/static_cast<double>(b) - 1.0));
}

// R4-3 (spec S4 3.I): the BITID lines of a P2 schedule build (none for today's layout): the schedule, its layers and rows
// per key coefficient; per layer its bits k, shift w, gadget, rows, transforms, EncV and noise per key coefficient (digit
// + dropped, and the dropped part alone); the model's E_layers and E_dropped. Called once from print_parameter_report's
// BITID block, whose existing lines keep their names with the schedule's values.
void bitid_schedule(const AmortizedScheme& scheme, const noise::Budget& model)
{
#if defined(BLIND_ROTATION_P2)
    const p2::Schedule& sched = scheme.p2_schedule();
    if( sched.is_default ) return;
    bitid_s("blind_rotation.schedule", sched.text);
    bitid_u("blind_rotation.layers", sched.layers.size());
    bitid_u("blind_rotation.rows_per_coeff", sched.rows_per_coeff(P2_K0_DERIVED));
    const std::vector<noise::LayerTerm> terms = schedule_layer_terms(sched);
    for( size_t m=0; m<sched.layers.size(); m++ ) {
        const p2::LayerShape& s = sched.layers[m];
        const helper::Gadget& g = sched.gadgets.at(s.gadget);
        double digit = 0, dropped = 0;
        layer_noise_of(scheme, terms[m], digit, dropped);
        const std::string pre = helper::str_cat({ "blind_rotation.layer", std::to_string(m), "." });
        bitid_u(pre + "k", s.k);
        bitid_u(pre + "shift", s.shift());
        bitid_s(pre + "gadget", helper::gadget_str(g));
        bitid_u(pre + "rows", g.rows());
        bitid_u(pre + "transforms", 1 + g.fwd());
        bitid_u(pre + "encv", sched.encv(m, P2_K0_DERIVED));
        bitid_f(pre + "noise", digit + dropped);
        bitid_f(pre + "dropped", dropped);
    }
    bitid_f("model.E_layers", model.E_layers);
    bitid_f("model.E_dropped", model.E_dropped);
#else
    (void)scheme; (void)model;
#endif
}

void print_parameter_report(AmortizedScheme& scheme)
{
    const char* dist_name[3] = { "ternary", "uniform", "centered binomial" };
    printf("\n%sParameters%s\n", BOLD_WHITE, RESET);
#if defined(CONFIG_AMORTIZED_1024)
    printf("  %sWARNING: n=1024 is estimated below 128-bit security; paper reproduction only%s\n", RED, RESET);
#endif
    print_seed_warning();
    printf("  n=%lu  N=%lu  q=%lu  Q=%lu  h=%lu  R_pos=2^%zu\n", n, N, q, Q, hamming, l_pos);
    const NoiseDist& noise_d = scheme.acc_noise_dist();   // R4-4: the scheme's noise
    printf("  bsk/ksk_aut noise: %s (param %u), variance %.3g\n",
           dist_name[noise_d.kind], noise_d.param, noise_d.variance());
    // R4-4 (design_presets 3.1): the noise may be as wide as the key f_Q = 1 + 2p f' (variance 2p^2); the DvW
    // estimator of the accumulator ring reads the narrower of the two
    const double var_fQ = 2.0*static_cast<double>(scheme.message_modulus())*static_cast<double>(scheme.message_modulus());
    const std::string s5 = acc_s5_tag(noise_d.variance());
    printf("  accumulator noise rule (R4-4): variance %.6g <= Var(f_Q) = 2p^2 = %.6g (p=%lu, f_Q = 1 + %lu f'); DvW input "
           "min(Var(f_Q), variance) = %.6g; Q = %lu = 2^%.3f%s\n", noise_d.variance(), var_fQ, scheme.message_modulus(),
           2*scheme.message_modulus(), std::min(var_fQ, noise_d.variance()), Q, std::log2(static_cast<double>(Q)), s5.c_str());
    printf("  gadgets: base (B_q=%lu, l_q=%zu, drop_q=%lu)  accumulator %s  automorphism %s\n",
           scheme.gadget_q.base, scheme.l_q, scheme.gadget_q.drop,
           helper::gadget_str(scheme.gadget_Q).c_str(), helper::gadget_str(scheme.gadget_aut).c_str());
    if( scheme.ks_raised() ) {
        // R4-1: the "base" gadget above is the gadget at Q'
        const uint64_t Qk = scheme.ks_modulus();
        printf("  external key switch at Q' (R4-1, KS_QBITS=%lu): Q'=%lu (2^%.3f, the largest prime = 1 mod 2^14 below 2^%lu), "
               "gadget at Q' (B'=%lu, l'=%zu, drop'=%lu), KSK %.2f MiB (N l' n 4 bytes)\n", static_cast<unsigned long>(ks_qbits),
               static_cast<unsigned long>(Qk), std::log2(static_cast<double>(Qk)), static_cast<unsigned long>(ks_qbits),
               scheme.gadget_q.base, scheme.l_q, scheme.gadget_q.drop, static_cast<double>(N)*scheme.l_q*n*4/(1024.0*1024.0));
        printf("    chain: accumulators Q -> Q' (round(Q'/Q c)), key switch at Q' under F (KSK (e + g' f_Q[i]) F^-1 mod Q'), "
               "n-ring ciphertext Q' -> q\n");
    }

#if defined(LEGACY_BOOTSTRAP)
    printf("  blind rotation: original implementation (LEGACY_BOOTSTRAP)\n");
#elif defined(BLIND_ROTATION_P2)
    if( scheme.p2_schedule().is_default ) {
        printf("  blind rotation: P2, %zu two-bit layers%s, %zu EncV per key coefficient%s\n", scheme.p2_layers2(),
               scheme.p2_has_last() ? " + one 1-bit layer" : "", scheme.p2_encv_per_coeff(),
  #ifdef P2_DERIVE_K0
               " (K_0 of each 2-bit layer not stored: <g^-1(c),K_0> = c - P_1 - P_2 - P_3)"
  #else
               ""
  #endif
               );
    } else {
        print_schedule_report(scheme);   // R4-3: the schedule and one line per layer
    }
#else
    printf("  blind rotation: P0 (NTT-domain accumulators, 1-bit CMux), %zu EncV per key coefficient\n", l_pos+1);
#endif
#if MSG_BITS > 1
    printf("  messages (P3-C): Z_%lu with a padding bit, phase m q/(2p); accumulator key f_Q = 1 + %lu f'\n",
           scheme.message_modulus(), 2*scheme.message_modulus());
#endif

    const double MiB = 1024.0*1024.0;
    const double ct_b   = static_cast<double>(n)*8;
#if defined(BLIND_ROTATION_P2)
    const double encv = static_cast<double>(scheme.p2_encv_per_coeff());
    // R4-3: the BSK from the schedule's rows per key coefficient (each layer's EncV times its gadget's rows; today's layout:
    // EncV x l_Q, the same number)
    const double bsk_rows = static_cast<double>(scheme.p2_schedule().rows_per_coeff(P2_K0_DERIVED));
#else
    const double encv = static_cast<double>(l_pos+1);
    const double bsk_rows = encv*scheme.l_Q;
#endif
    const double bsk_b  = static_cast<double>(hamming)*bsk_rows*N*8;
    const double aut_b  = static_cast<double>(scheme.get_ksk_aut().size())*N*8;   // 0 if not generated
    const double ksk_b  = static_cast<double>(N)*scheme.l_q*n*4;   // P3-B: 32-bit words
    const double tk_b   = static_cast<double>(scheme.two_key_ksk_bytes());   // P3-A: 0 with one key
    char tk_txt[64] = "";
    if( tk_b>0 ) snprintf(tk_txt, sizeof(tk_txt), "two-key KSK %.2f MiB, ", tk_b/MiB);
    // R4-2b: the BSK in the layout actually stored when the P2 layers hold u32 panels (the blocks' keys): the panels, the
    // Poly keys kept next to them (if any) and the odd layer's 8-byte rows; the BITID size lines stay the parameter-derived
    // 8-byte figures above. Without panels (hexl, P0 builds) the line is the one it always was.
    const AmortizedScheme::P2KeyBytes p2b = scheme.p2_key_bytes();
    if( p2b.panels==0 ) {
        printf("  sizes (BSK, ksk_aut: 8-byte words; KSK: 4-byte words): ciphertext %.1f KiB, BSK %.2f MiB, ksk_aut %.3f MiB, KSK %.2f MiB, %skeys %.2f MiB\n",
               ct_b/1024.0, bsk_b/MiB, aut_b/MiB, ksk_b/MiB, tk_txt, (bsk_b+aut_b+ksk_b+tk_b)/MiB);
    } else {
        const double stored = static_cast<double>(p2b.panels + p2b.poly + p2b.last);
        char parts[160];
        snprintf(parts, sizeof(parts), "%s%s", p2b.poly ? " + the Poly keys kept as 8-byte words" : "",
                 p2b.last ? " + the odd 1-bit layer's keys as 8-byte words" : "");
        printf("  sizes (BSK as stored: u32 panels%s; ksk_aut: 8-byte words; KSK: 4-byte words): ciphertext %.1f KiB, "
               "BSK %.2f MiB as u32 panels (%s; %.2f MiB as 8-byte words), ksk_aut %.3f MiB, KSK %.2f MiB, %skeys %.2f MiB\n",
               parts, ct_b/1024.0, stored/MiB, kern::name(scheme.kernel_plan().resolved), bsk_b/MiB, aut_b/MiB, ksk_b/MiB, tk_txt,
               (stored+aut_b+ksk_b+tk_b)/MiB);
    }
    print_threads_report(scheme);   // R4-5
    print_kernels_report(scheme);   // R4-2

    double E_build = 0;
    auto model = build_model(scheme, &E_build);
    noise::print(model, q);
#if defined(BLIND_ROTATION_P2)
    if( !scheme.p2_schedule().is_default ) print_schedule_terms(scheme, model);   // R4-3
    const char* model_name = "P2 model";
#else
    const char* model_name = "corrected model";
#endif
    if( scheme.two_key() ) {
        const auto& g = scheme.two_key_gadget();
        printf("  two keys (P3-A): users and the external KSK under a dense ternary F; blind rotation under a sparse f_s (h=%lu)\n", hamming);
        printf("    switch F -> f_s: base 2, l=%zu NAF digits, sigma_e=%.2f (2^%.2f, %s), V_2k = n W (sigma_e^2 + 1/12) = %.4g (sigma %.1f, W=%.3f)\n",
               g.L, scheme.two_key_sigma(), std::log2(scheme.two_key_sigma()),
               two_key_sigma_source().c_str(), model.V_2k, std::sqrt(model.V_2k),
               helper::naf_weight_mean(q));
#ifdef TWO_KEY_QSIGMA_BITS
        {   // R4-4 (design_presets 4.2, 4.5): the floor of sigma_e (setup_two_key() refused anything below it)
            const double smin = noise::two_key_sigma_floor(q, QSIGMA_BITS);
            printf("    sigma_e floor (R4-4, TWO_KEY_QSIGMA_BITS=%u): sigma_min = max(1, q/2^%u) = %.2f (q/sigma_min = 2^%.2f); "
                   "sigma_e = %.2f >= sigma_min; the f_s estimate must be run at sigma_min (design_presets 4.2, 4.5)\n",
                   QSIGMA_BITS, QSIGMA_BITS, smin, std::log2(static_cast<double>(q)/smin), scheme.two_key_sigma());
        }
#endif
        // R4-4: with LUT_KAPPA both values are for a sum of kappa outputs
        printf("    %s: p_fail with the switch 2^%.1f (without 2^%.1f); q/sigma_e = 2^%.2f\n", model_name,
               MSG_BITS>1 ? noise::log2_pfail_lut(model, E_build, q, LUT_KAPPA_V) : noise::log2_pfail_nand(model, E_build, q),
               MSG_BITS>1 ? noise::log2_erfc_threshold(q/(4.0*model.p), LUT_KAPPA_V*E_build + model.E_round)
                          : noise::log2_pfail(E_build, q),
               std::log2(static_cast<double>(q)/scheme.two_key_sigma()));
        // R4-1: at the floor sigma_e = 1 (the most room any sigma_e leaves; the f_s estimator gate runs there)
        printf("    %s: p_fail at the floor sigma_e = 1: 2^%.1f\n", model_name, model_log2_pfail_sigma1(model, E_build, LUT_KAPPA_V));
    }
#if MSG_BITS > 1
    noise::print_lut(model, E_build, q, model_name, LUT_KAPPA_V);
    const double lp = noise::log2_pfail_lut(model, E_build, q, LUT_KAPPA_V);
#else
    (void)model_name;
    const double lp = noise::log2_pfail_nand(model, E_build, q);
#endif
#ifdef LUT_KAPPA
    // R4-4 (design_presets 2.7)
    if( MSG_BITS>1 ) {
        printf("  LUT_KAPPA=%g: the next bootstrap reads sums of %g outputs (sum of w^2 = kappa): the predicted p_fail, the "
               "warning, the claim lines and sigma_e use kappa (design_presets 2.7)\n", LUT_KAPPA_V, LUT_KAPPA_V);
    } else {
        printf("  LUT_KAPPA=%g: no effect on NAND (the NAND formula has no kappa)\n", LUT_KAPPA_V);
    }
#endif
#ifdef P_FAIL_CLAIM
    // R4-4 (design_presets 2.7): the warning compares with the claim
    if( lp > P_FAIL_CLAIM ) {
        printf("  %sWARNING: predicted p_fail 2^%.1f is above the claimed 2^%d (P_FAIL_CLAIM)%s\n", RED, lp, P_FAIL_CLAIM, RESET);
    }
#else
    if( lp > -64.0 ) {
        printf("  %sWARNING: predicted p_fail 2^%.1f is above the 2^-64 target%s\n", RED, lp, RESET);
    }
#endif
#ifdef P_FAIL_CLAIM
    // R4-0: the claimed p_fail (FAILURE_PROBABILITY checks the measured noise against it). R4-1: in a two-key
    // build without TWO_KEY_SIGMA it also sets the sigma_e target, 2^(P_FAIL_CLAIM - 2) (setup_two_key())
    if( lp <= P_FAIL_CLAIM ) {
        printf("  claim (P_FAIL_CLAIM): p_fail <= 2^%d per output; the model gives 2^%.1f\n", P_FAIL_CLAIM, lp);
    } else {
        printf("  %sclaim (P_FAIL_CLAIM): p_fail <= 2^%d per output; the model gives 2^%.1f, above the claim%s\n",
               RED, P_FAIL_CLAIM, lp, RESET);
    }
    // R4-1: the 2-bit margin. sigma_e of a two-key build targets 2^(claim - 2) unless TWO_KEY_SIGMA is given
    // (the largest sigma_e within the target puts the model at the target up to rounding: 1e-9 bit)
    const bool margin_met = lp <= P_FAIL_CLAIM - 2 + 1e-9;
    // a model just above the target rounds to it with %.1f, so a missed margin also prints the gap
    char gap[64] = "";
    if( !margin_met ) snprintf(gap, sizeof(gap), "%.3g bit ", lp - (P_FAIL_CLAIM - 2));
    printf("  %sclaim margin: the model's 2^%.1f is %s%s 2^%d = P_FAIL_CLAIM - 2 (2-bit margin %s)%s\n", margin_met ? "" : RED,
           lp, gap, margin_met ? "at or below" : "above", P_FAIL_CLAIM - 2, margin_met ? "met" : "NOT met", margin_met ? "" : RESET);
#endif

    printf("  security inputs (run the original estimators; nothing is estimated here):\n");
    printf("    accumulator ring, DvW estimator: N=%lu, Q=%lu, variance %.3g (noise of bsk/ksk_aut)%s\n",
           N, Q, noise_d.variance(), s5.c_str());
    // R4-4 (design_presets 3.2, 3.7): f' and the noise as an LWE instance of dimension N, a second view that DvW does
    // not cover
    char noise_le[48];
    if( noise_d.kind==NoiseDist::UNIFORM )  snprintf(noise_le, sizeof(noise_le), "uniform {-%u..%u}", noise_d.param, noise_d.param);
    else if( noise_d.kind==NoiseDist::CBD ) snprintf(noise_le, sizeof(noise_le), "CBD(%u)", noise_d.param);
    else                                    snprintf(noise_le, sizeof(noise_le), "ternary: CBD(1)");
    printf("    accumulator ring, Lattice Estimator (LWE view of f', design_presets 3.2): n=N=%lu, q=Q=%lu, secret f' ternary "
           "(P(0) = 1/2: CBD(1)), error the bsk/ksk_aut noise (%s, variance %.6g), m = 2N = %lu and 16N = %lu%s\n",
           N, Q, noise_le, noise_d.variance(), 2*N, 16*N, s5.c_str());
#if defined(BLIND_ROTATION_P2)
    if( !scheme.p2_schedule().is_default ) print_schedule_samples(scheme);   // R4-3
#endif
    double base_variance = static_cast<double>(hamming)/static_cast<double>(n);
    if( scheme.two_key() ) {
        const double se = scheme.two_key_sigma();
        printf("    base ring, user key F (ternary, P(0) = 1/2): DvW estimator n=%lu, q=%lu, variance 0.5 (key and noise alike)\n", n, q);
        printf("    base ring, sparse key f_s: Lattice Estimator n=%lu, q=%lu, secret sparse ternary weight %lu, error Gaussian "
               "sigma_e=%.2f; samples: n from K_0 alone, up to %zu n from all K_l (errors e_l - 2 e_(l-1), sigma_e sqrt 5)\n",
               n, q, hamming, se, scheme.two_key_gadget().L);
#ifdef TWO_KEY_QSIGMA_BITS
        printf("    base ring, sparse key f_s at the floor: the same Lattice Estimator instance with sigma_e = sigma_min = %.2f (the "
               "weakest sigma_e this floor admits)\n", noise::two_key_sigma_floor(q, QSIGMA_BITS));
#endif
        base_variance = std::min(static_cast<double>(hamming)/static_cast<double>(n), se*se + 0.5);
        printf("    base ring, sparse key f_s: DvW estimator n=%lu, q=%lu, variance min(h/n, sigma_e^2 + 1/2) = %.4f\n", n, q,
               base_variance);
        print_rejection_delta();   // R4-4
        if( scheme.ks_raised() ) {
            // R4-1: the KSK is a new instance S4 (design_ks 7.1-7.2): F and its noise at Q'
            const uint64_t Qk = scheme.ks_modulus();
            printf("    raised key switch (S4), user key F at Q': DvW estimator n=%lu, q=Q'=%lu, variance 0.5 (F and the KSK noise "
                   "alike); Lattice Estimator n=%lu, q=Q'=%lu, secret CBD(1), error CBD(1), m = 2n = %lu up to N l' n = %zu (every KSK row)\n",
                   n, static_cast<unsigned long>(Qk), n, static_cast<unsigned long>(Qk), 2*n, static_cast<size_t>(N)*scheme.l_q*n);
        }
    } else {
        printf("    base ring, DvW estimator: n=%lu, q=%lu, variance h/n = %.4f (sparse key)\n",
               n, q, static_cast<double>(hamming)/static_cast<double>(n));
        printf("    base ring, Lattice Estimator: n=%lu, q=%lu, secret sparse ternary weight %lu, error ternary (var 0.5)\n",
               n, q, hamming);
        print_rejection_delta();   // R4-4
    }

    // R4-0: the numbers of this report, machine-readable (scripts/bitid.sh)
    bitid_u("param.n", n);
    bitid_u("param.N", N);
    bitid_u("param.q", q);
    bitid_u("param.Q", Q);
    bitid_u("param.h", hamming);
    bitid_u("param.l_pos", l_pos);
    bitid_u("param.msg_p", scheme.message_modulus());
    bitid_f("param.acc_noise_variance", noise_d.variance());
    bitid_u("param.q_ks", scheme.ks_modulus());   // R4-1: modulus of the external key switch (q by default)
    bitid_u("gadget.q.base", scheme.gadget_q.base);
    bitid_u("gadget.q.l", scheme.l_q);
    bitid_u("gadget.q.drop", scheme.gadget_q.drop);
    bitid_s("gadget.Q.widths", helper::gadget_str(scheme.gadget_Q));
    bitid_u("gadget.Q.l", scheme.l_Q);
    bitid_s("gadget.aut.widths", helper::gadget_str(scheme.gadget_aut));
    bitid_u("gadget.aut.l", scheme.l_aut);
#if defined(LEGACY_BOOTSTRAP)
    bitid_s("blind_rotation", "LEGACY");
#elif defined(BLIND_ROTATION_P2)
    bitid_s("blind_rotation", "P2");
    bitid_u("blind_rotation.p2_layers2", scheme.p2_layers2());
    bitid_u("blind_rotation.p2_has_last", scheme.p2_has_last() ? 1 : 0);
#else
    bitid_s("blind_rotation", "P0");
#endif
    bitid_f("blind_rotation.encv_per_coeff", encv);
    bitid_schedule(scheme, model);   // R4-3: the schedule's lines (P2 schedule builds only)
    bitid_f("size.ciphertext_bytes", ct_b);
    bitid_f("size.bsk_bytes", bsk_b);
    bitid_f("size.ksk_aut_bytes", aut_b);
    bitid_f("size.ksk_bytes", ksk_b);
    bitid_f("size.two_key_ksk_bytes", tk_b);
    bitid_f("size.keys_bytes", bsk_b+aut_b+ksk_b+tk_b);
    bitid_f("model.scale", model.scale);
    bitid_f("model.E_acc0", model.E_acc0);
    bitid_f("model.dE_ep", model.dE_ep);
    bitid_f("model.E_ksaut", model.E_ksaut);
    bitid_f("model.E_ms", model.E_ms);
    bitid_f("model.E_ks", model.E_ks);
    bitid_f("model.E_round", model.E_round);
    bitid_f("model.V_2k", model.V_2k);
    bitid_f("model.E_paper", model.E_paper);
    bitid_f("model.E_corrected", model.E_corrected);
    bitid_f("model.E_p2", model.E_p2);
    bitid_f("model.log2_pfail_nand_paper", noise::log2_pfail(model.E_paper, q));
    bitid_f("model.log2_pfail_nand_corrected", noise::log2_pfail(model.E_corrected, q));
    bitid_f("model.log2_pfail_nand_p2", noise::log2_pfail(model.E_p2, q));
    bitid_f("model.E_out", E_build);
    bitid_f("model.sigma", std::sqrt(E_build));
    bitid_f("model.log2_pfail", lp);
    if( scheme.two_key() ) {
        bitid_u("two_key.l", scheme.two_key_gadget().L);
        bitid_f("two_key.sigma_e", scheme.two_key_sigma());
        bitid_f("two_key.W", helper::naf_weight_mean(q));
        bitid_f("two_key.log2_pfail_without", MSG_BITS>1 ? noise::log2_erfc_threshold(q/(4.0*model.p), LUT_KAPPA_V*E_build + model.E_round)
                                                         : noise::log2_pfail(E_build, q));
        bitid_f("two_key.log2_pfail_sigma1", model_log2_pfail_sigma1(model, E_build, LUT_KAPPA_V));   // R4-1
#ifdef TWO_KEY_QSIGMA_BITS
        bitid_u("two_key.qsigma_bits", QSIGMA_BITS);                              // R4-4
        bitid_f("two_key.sigma_min", noise::two_key_sigma_floor(q, QSIGMA_BITS));
#endif
    }
#ifdef LUT_KAPPA
    bitid_f("lut.kappa", LUT_KAPPA_V);   // R4-4
#endif
#if MSG_BITS > 1
    bitid_f("lut.half_box", q/(4.0*model.p));
    bitid_f("lut.sigma_round", std::sqrt(model.E_round));
    bitid_f("lut.log2_pfail_sum2", noise::log2_pfail_lut(model, E_build, q, 2.0));
#endif
#ifdef P_FAIL_CLAIM
    bitid_f("claim.log2_pfail", P_FAIL_CLAIM);
    bitid_f("claim.log2_margin_target", P_FAIL_CLAIM - 2);
    bitid_u("claim.margin_met", lp <= P_FAIL_CLAIM - 2 + 1e-9 ? 1 : 0);
#endif
    if( scheme.two_key() && !(TWO_KEY_SIGMA>0) ) bitid_f("two_key.target", TWO_KEY_TARGET);   // log2 p_fail target of sigma_e
    if( scheme.ks_raised() ) {
        // R4-1: the raised key switch
        bitid_u("ks.qbits", ks_qbits);
        bitid_u("ks.q_ks", scheme.ks_modulus());
        bitid_u("ks.gadget.base", scheme.gadget_q.base);
        bitid_u("ks.gadget.l", scheme.l_q);
        bitid_u("ks.gadget.drop", scheme.gadget_q.drop);
        bitid_f("ks.ksk_bytes", ksk_b);
        bitid_f("ks.scale", model.ks_scale);
        bitid_f("ks.E_ms1", model.E_ms1);
        bitid_f("ks.E_ms2", model.E_ms2);
        bitid_f("ks.E_ks_gadget", model.E_ks_gadget);
        bitid_f("ks.E_ks_drop", model.E_ks_drop);
    }
    bitid_f("sec.base_variance", base_variance);
}


#ifdef BENCH_THREADS_LIST
// R4-5, cmake -DBENCH_THREADS=t1,t2,...: the bootstrap of this run (same keys, same input) for every
// listed thread count, interleaved round by round for BENCH_ITERS rounds (each round runs every count
// once, in the listed order), then one row per count: latency mean / sd / min / max, amortized,
// throughput, core-time per message (T x latency / n), speed-up and efficiency against T = 1 (or the
// first entry). Core-time and efficiency count the largest team OpenMP actually gave the count's
// bootstraps (fewer than T under OMP_THREAD_LIMIT or OMP_DYNAMIC; the row then shows "T (team)").
// The counts are explicit: OMP_NUM_THREADS does not change them. Every output is compared with this
// run's CIPHERTEXT_HASH. Timing only: nothing here enters a BITID line.
template <class Boot>
void thread_sweep(AmortizedScheme& scheme, Boot&& boot, uint64_t ref_hash)
{
    const std::vector<int> Ts = { BENCH_THREADS_LIST };
    const int T_run = scheme.threads();
    std::string list;
    for( int T : Ts ) list += (list.empty() ? "" : ",") + std::to_string(T);
    const par::ThreadDefaults d = par::thread_defaults();
    printf("\n%sThread sweep (BENCH_THREADS=%s): schedule %s (%s), %d round%s, thread counts interleaved, same keys and input%s\n",
           BOLD_WHITE, list.c_str(), par::sched_name(scheme.schedule()), d.sched_from.c_str(), iter, iter==1 ? "" : "s", RESET);
    printf("  %s, %s, %s, affinity %d CPUs\n", env_or("OMP_PROC_BIND", "unset").c_str(), env_or("OMP_PLACES", "unset").c_str(),
           env_or("OMP_WAIT_POLICY", "unset").c_str(), par::team_cpus(*std::max_element(Ts.begin(), Ts.end())));

    // every count's context is sized before anything is timed (a count's first bootstrap then allocates nothing)
    for( int T : Ts ) {
        scheme.set_threads(T);
        scheme.prepare_context(scheme.context());
    }
    const size_t C = Ts.size();
    std::vector<std::vector<double>> lat(C);
    std::vector<int> team(C, 0);
    std::vector<std::string> differ;
    for( int r=0; r<iter; r++ ) {
        for( size_t c=0; c<C; c++ ) {
            scheme.set_threads(Ts[c]);
            scheme.context().max_team = 0;
            const auto t0 = std::chrono::steady_clock::now();
            const Poly out = boot();
            const auto t1 = std::chrono::steady_clock::now();
            lat[c].push_back(std::chrono::duration<double, std::micro>(t1-t0).count());
            team[c] = std::max(team[c], scheme.context().max_team);
            CoeffHash h;
            h.add(out);
            if( h.h!=ref_hash ) {
                char buf[96];
                snprintf(buf, sizeof(buf), "T=%d round %d: %016llx", Ts[c], r+1, static_cast<unsigned long long>(h.h));
                differ.push_back(buf);
            }
        }
    }
    scheme.set_threads(T_run);

    size_t ref = 0;   // the T = 1 entry, else the first
    for( size_t c=0; c<C; c++ ) if( Ts[c]==1 ) { ref = c; break; }
    auto mean_of = [](const std::vector<double>& v) { double s = 0; for( double x : v ) s += x; return s/static_cast<double>(v.size()); };
    const double ref_mean = mean_of(lat[ref]);
    const double ref_team = static_cast<double>(std::max(1, team[ref]));
    printf("  %-8s | %10s %9s %10s %10s | %12s | %12s | %12s | %8s | %10s\n", "T (team)", "latency ms", "sd", "min", "max",
           "amortized ms", "messages/s", "core-time ms", "speed-up", "efficiency");
    for( size_t c=0; c<C; c++ ) {
        const double m = mean_of(lat[c]);
        double v = 0, lo = lat[c][0], hi = lat[c][0];
        for( double x : lat[c] ) { v += (x-m)*(x-m); lo = std::min(lo, x); hi = std::max(hi, x); }
        const double sd = std::sqrt(v/static_cast<double>(lat[c].size()));
        const double sp = ref_mean/m;
        const double tc = static_cast<double>(std::max(1, team[c]));   // the threads that actually ran
        char tt[32];
        if( team[c]!=Ts[c] ) snprintf(tt, sizeof(tt), "%d (%d)", Ts[c], team[c]);
        else                 snprintf(tt, sizeof(tt), "%d", Ts[c]);
        printf("  %-8s | %10.1f %9.1f %10.1f %10.1f | %12.4f | %12.1f | %12.4f | %8.2f | %10.2f\n", tt, m/1000.0, sd/1000.0,
               lo/1000.0, hi/1000.0, m/n/1000.0, static_cast<double>(n)/(m*1e-6), tc*m/n/1000.0, sp, sp*ref_team/tc);
    }
    printf("  (latency per bootstrap of n = %lu messages; amortized = latency / n; core-time = T x latency / n; speed-up and "
           "efficiency against T = %d%s; team = the largest actual OpenMP team when it differs from T, and then the T of "
           "core-time and efficiency)\n",
           n, Ts[ref], Ts[ref]==1 ? "" : ", the first entry (no T = 1 in the list)");
    if( differ.empty() ) {
        printf("%sciphertexts identical across thread counts: yes (hash %016llx = CIPHERTEXT_HASH, %zu bootstraps)%s\n", GREEN,
               static_cast<unsigned long long>(ref_hash), C*static_cast<size_t>(iter), RESET);
    } else {
        printf("%sciphertexts identical across thread counts: NO (CIPHERTEXT_HASH %016llx;", RED, static_cast<unsigned long long>(ref_hash));
        for( const auto& s : differ ) printf(" %s;", s.c_str());
        printf(")%s\n", RESET);
    }
}
#endif


//---------------------------
//   Bootstrapping (amorted)
//---------------------------

void benchmark_amortized_bootstrapping()
{
    printf("\n\n%s%s%s\n", BOLD_CYAN, "Start Amortized Bootstrapping", RESET);

    AmortizedScheme scheme;
    uint64_t delta_q   = (q+2) / 4;

    Timer timer("Total");

    printf("\n%s%s%s\n", BR_YELLOW, "Key Generation ...", RESET);

    auto t0 = timer.GetElapsedMicroseconds();
    keygen_amortized(scheme);
    auto t1 = timer.GetElapsedMicroseconds();
    print_parameter_report(scheme);

    printf("  Base scheme: n=%lu, q=%lu\n", n, q);
    scheme.get_sk().print("  > f ");
    scheme.get_sk_inv().print("  > f'");
    printf("  Accumulator scheme: N=%lu, Q=%lu\n", N, Q);
    scheme.get_acc_sk().print("  > f_bs ");
    scheme.get_acc_inv().print("  > f'_bs");

    printf("\n%s%s%s\n", BR_YELLOW, "Sampling ...", RESET);

#if MSG_BITS > 1
    // P3-C: random messages in Z_p and a random lookup table
    (void)delta_q;
    const uint64_t delta_m = AmortizedScheme::msg_delta(q, MSG_P);
    Poly pt = generate_random_message(n, q, MSG_P);
    const auto lut = scheme.make_lut(random_lut_table(MSG_P, false));
    printf("  LUT on Z_%lu:", MSG_P);
    for( auto v : lut.table ) printf(" %lu", v);
    printf("\n");

    Poly gt(n, q);
    for( size_t i=0; i<n; i++ ) gt[i] = lut.table[pt[i]];

    auto t2 = timer.GetElapsedMicroseconds();
    auto out = scheme.encrypt(pt, delta_m);
    auto t3 = timer.GetElapsedMicroseconds();
    auto t4 = t3;
#else
    Poly pt_a = generate_random_binary(n, q);
    Poly pt_b = generate_random_binary(n, q);

    Poly gt(n, q);
    for( size_t i=0; i<n; i++ ) gt[i] = (pt_a[i]+pt_b[i])<2 ? 1 : 0;

    auto t2 = timer.GetElapsedMicroseconds();
    auto ct_a  = scheme.encrypt(pt_a, delta_q);
    auto ct_b  = scheme.encrypt(pt_b, delta_q);

    auto t3 = timer.GetElapsedMicroseconds();
    auto out = scheme.nand(ct_a, ct_b);
    auto t4 = timer.GetElapsedMicroseconds();
#endif

    printf("\n%s%s%d%s%s\n", BR_YELLOW, "Bootstrapping (iteration: ", iter, ") ...", RESET);

    Poly bs(n,q);

#ifdef ENABLE_PROFILE
    scheme.reset_ep_count();
    prof::reset();
#endif

    // the bootstrap this run times (the R4-5 thread sweep repeats it with the same keys and input)
    auto boot = [&]() {
#if MSG_BITS > 1
        return scheme.bootstrapping_lut(out, lut);
#else
        return scheme.bootstrapping(out);
#endif
    };

    std::vector<double> t_iter;
    scheme.context().max_team = 0;   // R4-5: the largest team OpenMP gives the timed bootstraps (core-time below)
    const double cpu0 = process_cpu_us();
    auto t5 = timer.GetElapsedMicroseconds();
    for( size_t i=0; i<iter; i++ ) {
        auto s = timer.GetElapsedMicroseconds();
        bs = boot();
        t_iter.push_back(static_cast<double>(timer.GetElapsedMicroseconds()-s));
    }
    auto t6 = timer.GetElapsedMicroseconds();
    const double t_cpu = process_cpu_us() - cpu0;
    const uint64_t bs_hash = print_ciphertext_hash(bs);

#if MSG_BITS > 1
    auto res = scheme.decrypt_msg(bs, MSG_P);
    double t_encrypt = (double)(t3-t2);
#else
    auto f   = scheme.get_sk();
    auto res = poly_mul(bs, f, n, q);
    for( size_t i=0; i<res.size(); i++ ) {
        res[i] = ((4*res[i] + q/2) / q ) % 2;
    }
    double t_encrypt = (double)(t3-t2)/2.0;
#endif

    bool is_passed = equal(gt, res);
    double t_keygen  = (double)(t1-t0);
    double t_he_nand = (double)(t4-t3);
    double t_bs      = (double)(t6-t5);

    printf("\n%s%s%s\n", BOLD_CYAN, LINE, RESET);
    printf("%s%-20s | %-12s | %-12s%s\n", BOLD_WHITE, "Operation", "Time (us)", "Time (ms)", RESET);
    printf("%s%s%s\n", BOLD_CYAN, LINE, RESET);

    printf("%s%-20s%s | %12.2f | %12.4f\n", YELLOW, "KeyGen", RESET, t_keygen, t_keygen/1000.0);
    printf("%s%-20s%s | %12.2f | %12.4f\n", YELLOW, "Encrypt", RESET, t_encrypt, t_encrypt/1000.0);
#if MSG_BITS > 1
    (void)t_he_nand;
    printf("%s%s (LUT on Z_%lu, n=%d):%s\n", BOLD_WHITE, "Bootstrap", MSG_P, iter, RESET);
#else
    printf("%s%-20s%s | %12.2f | %12.4f\n", YELLOW, "Hom. NAND", RESET, t_he_nand, t_he_nand/1000.0);
    printf("%s%s (n=%d):%s\n", BOLD_WHITE, "Bootstrap", iter, RESET);
#endif
    printf("  %-18s | %12.2f | %12.4f\n", "Latency", t_bs/iter, (t_bs/iter)/1000.0);
    printf("  %-18s | %12.2f | %12.4f\n", "Amortized", t_bs/(n*iter), (t_bs/(n*iter))/1000.0);
    if( iter>1 ) {
        double m1 = 0, m2 = 0, lo = t_iter[0], hi = t_iter[0];
        for( double t : t_iter ) { m1 += t; m2 += t*t; lo = std::min(lo, t); hi = std::max(hi, t); }
        m1 /= iter;
        const double sd = std::sqrt(std::max(0.0, m2/iter - m1*m1));
        printf("  %-18s | %12.2f | %12.4f   (std %.4f ms, min %.4f, max %.4f over %d runs)\n", "Amortized (stats)",
               m1/n, m1/n/1000.0, sd/n/1000.0, lo/n/1000.0, hi/n/1000.0, iter);
    }
    {
        // R4-5: messages per second, core-time per message (threads x latency / n: the number to set
        // against single-thread results) and the process CPU time per message (all threads, waiting included).
        // The threads of core-time are the largest team OpenMP actually gave the timed bootstraps, which
        // OMP_THREAD_LIMIT or OMP_DYNAMIC can make smaller than the T asked for.
        const int T  = scheme.context().team();
        const int Ta = std::max(1, scheme.context().max_team);
        const double core = static_cast<double>(Ta)*t_bs/(static_cast<double>(n)*iter);
        const double cpu  = t_cpu/(static_cast<double>(n)*iter);
        printf("  %-18s | %12.1f messages/s (n x %d runs / wall time)\n", "Throughput", static_cast<double>(n)*iter/(t_bs*1e-6), iter);
        if( Ta==T ) {
            printf("  %-18s | %12.2f | %12.4f   (T x latency / n, T = %d thread%s)\n", "Core-time / msg", core, core/1000.0, T, T==1 ? "" : "s");
        } else {
            printf("  %-18s | %12.2f | %12.4f   (T x latency / n, T = %d thread%s: the largest team OpenMP gave, %d asked for)\n",
                   "Core-time / msg", core, core/1000.0, Ta, Ta==1 ? "" : "s", T);
        }
        printf("  %-18s | %12.2f | %12.4f   (process CPU time / (n x %d runs), waiting threads included)\n", "CPU time / msg",
               cpu, cpu/1000.0, iter);
    }

#ifdef ENABLE_PROFILE
    uint64_t ep_total = scheme.get_ep_count()       / iter;
    uint64_t ep_sign  = scheme.get_ep_count_sign()  / iter;
    uint64_t ep_mpmul = scheme.get_ep_count_mpmul() / iter;
    uint64_t ep_aut   = scheme.get_ep_count_aut()   / iter;
    uint64_t ep_ks    = scheme.get_ep_count_ks()    / iter;
    printf("%s%s:%s\n", BOLD_WHITE, "External Products", RESET);
    printf("  %-18s | %12lu\n", "Total / bootstrap", ep_total);
    if( ep_sign )  printf("  %-18s | %12lu\n", "  - sign (l_Q)", ep_sign);
    if( ep_mpmul ) printf("  %-18s | %12lu\n", "  - mpmul (l_Q)", ep_mpmul);
    if( ep_aut )   printf("  %-18s | %12lu\n", "  - autKS (l_aut)", ep_aut);
    if( ep_ks )    printf("  %-18s | %12lu\n", "  - extKS (l_q)", ep_ks);
    printf("  %-18s | %12.4f\n", "Amortized / slot", (double)ep_total/(double)n);
    prof::print_report(t_bs, static_cast<double>(n*iter),
                       static_cast<double>(scheme.get_ep_count_sign()+scheme.get_ep_count_mpmul()), N, Q, n, q,
#if defined(LEGACY_BOOTSTRAP)
                       nullptr);   // the original blind rotation uses no kernel
#else
                       scheme.acc_engine());
#endif
#endif

    printf("%s%s%s\n", BOLD_CYAN, LINE, RESET);
    printf("%s%-20s%s : %s%s%s\n", BOLD_WHITE, "Verification", RESET, is_passed ? GREEN : RED, is_passed ? "✔ PASS" : "✘ FAIL", RESET);
    printf("%s%s%s\n", BOLD_CYAN, LINE, RESET);
    bitid_u("verification", is_passed ? 1 : 0);

#ifdef BENCH_THREADS_LIST
    thread_sweep(scheme, boot, bs_hash);
#else
    (void)bs_hash;
#endif
}


//---------------------------
//   Key Distribution
//---------------------------

void amortized_key_distribution()
{
    printf("\n\n%s%s%s\n", BOLD_CYAN, "Experiment: Reject Sampling", RESET);
#if defined(CONFIG_AMORTIZED_1024)
    printf("  %sWARNING: n=1024 is estimated below 128-bit security; paper reproduction only%s\n", RED, RESET);
#endif

    AmortizedScheme scheme;
    scheme.degree_upper_bound_test(100000);

    printf("%s%s%s\n", BOLD_CYAN, LINE, RESET);
}


//---------------------------
//   Failure Prob
//---------------------------

NoiseStats stats_fresh;
NoiseStats stats_bootstrap;
std::vector<NoiseStats> stats_bootstrap_key;   // R4-0: output noise of each key set
CoeffHash failure_hash;                        // R4-0: every bootstrapped ciphertext, in trial order
size_t fail_key = 0;                           // R4-0: index of the key set being measured

// R4-0: model sanity bands for the output rms / model sigma. They catch gross model errors, not a
// violated p_fail claim: two bits of p_fail are about 1% of sigma (see the claim gate).
const double BAND_POOLED_LO = 0.85, BAND_POOLED_HI = 1.05;
const double BAND_KEY_LO    = 0.80, BAND_KEY_HI    = 1.15;   // one key set (external key switch at q)
const double BAND_KEY_LO_RAISED = 0.85;                      // R4-4 (plan 6.2 row 2): one key set, raised key switch

// R4-0: a probe is one more measured error of FAILURE_PROBABILITY, pooled and per key set, against
// a model standard deviation, with a model sanity band for rms / model. The two-key switch is one;
// later steps register more (external key-switch pipeline, blind rotation).
struct Probe {
    std::string name;          // printed as [name]
    std::string id;            // BITID name
    std::string model_label;   // what the model sigma is, e.g. "sqrt(V_2k)"
    double band_lo = 0, band_hi = 0;
    double model_sigma = 0;
    std::string what;          // R4-1: printed after [name] when not empty, e.g. "[ext KS] pipeline"
    std::string no_band;       // R4-1: when not empty the probe is informational: no band, this reason instead
    NoiseStats pooled;
    std::vector<NoiseStats> per_key;

    void record(const std::vector<int64_t>& errs) {
        pooled.record_vector(errs);
        if( per_key.size()<=fail_key ) per_key.resize(fail_key+1);
        per_key[fail_key].record_vector(errs);
    }
};
std::vector<Probe> probes;

const Probe* find_probe(const std::string& name)
{
    for( const auto& p : probes ) if( p.name==name ) return &p;
    return nullptr;
}

Probe& get_probe(const std::string& name, const std::string& id, const std::string& model_label, double band_lo, double band_hi)
{
    for( auto& p : probes ) if( p.name==name ) return p;
    Probe p;
    p.name = name;  p.id = id;  p.model_label = model_label;  p.band_lo = band_lo;  p.band_hi = band_hi;
    probes.push_back(p);
    return probes.back();
}

// P3-A: noise added by the switch F -> f_s
Probe& two_key_probe() { return get_probe("two-key switch", "two_key_switch", "sqrt(V_2k)", 0.95, 1.05); }

// R4-1: [ext KS] pipeline, the error that finalize_ntt() adds to the phase: Q -> q_ks rounding, the
// external key switch at q_ks (and, raised, Q' -> q), against sqrt(E_ms + E_ks). Band [0.95, 1.05]
// with the raised key switch; informational at q, where the base-B_q digits (mean -1/2) leave a
// per-key offset of the key switch (IMPROVEMENTS section 6, item 5).
Probe& ext_ks_probe(bool raised)
{
    Probe& p = get_probe("ext KS", "ext_ks_pipeline", "sqrt(E_ms + E_ks)", raised ? 0.95 : 0.0, raised ? 1.05 : 0.0);
    p.what = "pipeline";
    p.no_band = raised ? "" : "informational at q: the base-B_q digits leave a per-key offset of the key switch";
    return p;
}

// R4-1: once per trial, after the trial's own bootstrap. n random accumulators c_k (uniform mod Q in
// the coefficient domain, given to finalize_ntt() in the NTT domain) go through finalize_ntt(), which
// adds the offset to every coefficient, switches Q -> q_ks, key-switches to the KS target key (F with
// two keys, the sparse key with one) and, raised, switches Q' -> q. The error of slot k against the
// exact (q/Q) ((c_k + offset) f_Q)_0 is AmortizedScheme::ks_pipeline_errors().
// The inputs come from a generator of its own (a fixed constant, the key set and the trial index):
// never make_seeded_rng(), never another sampler's stream. Nothing that later trials read changes,
// and the probe's ciphertexts are not folded into FAILURE_HASH, so every other FAILURE_PROBABILITY
// line stays as it is. LEGACY_BOOTSTRAP builds skip it (their path does not use finalize_ntt()).
void record_ext_ks_pipeline(AmortizedScheme& scheme, size_t trial)
{
#if defined(LEGACY_BOOTSTRAP)
    (void)scheme; (void)trial;
#else
    std::seed_seq seq{ 0x52344b31u, static_cast<uint32_t>(fail_key), static_cast<uint32_t>(trial) };
    std::mt19937_64 gen(seq);
    const auto errs = scheme.ks_pipeline_errors(gen, (Q + 4) / 8);   // the NAND offset (any offset is accounted for)
    ext_ks_probe(scheme.ks_raised()).record(errs);
#endif
}

// R4-3 (spec S4 3.G): [blind rotation], the error of the blind rotation alone, in the Q domain, against sqrt(blind_p2), the
// model's bracket before (q/Q)^2 (the schedule's, or today's layout's: E_ACC0 + the layers + E_ksaut with a 1-bit tail).
// Per slot k: the INTT of accumulator row k plus the finalize offset, the constant coefficient of (coefficients x f_Q)
// (negacyclic, one N-term sum, exact in __int128), minus the expected value round(Q L_k / (2p)) (L_k: the slot's NAND
// output bit with p = 2, or its LUT value), centred mod Q: as scripts/experiments/lut_stage_split.cpp computes it. Band
// [0.85, 1.05] (expected 0.95-0.99: the digit model is conservative by 1-5 % in sigma per layer, design_stacka 4.1).
// It only reads the accumulators that finalize_ntt() then switches: it draws no random number and writes nothing the
// trials read, so FAILURE_HASH and every other statistic stay as they were. P2 builds (the trial's bootstrap is
// blind_rotate_p2 + this + finalize_ntt, the calls bootstrapping() makes). A LUT chain records the probe after its
// misread split (failure_test_lut) and leaves the misread slots out, as every other statistic (R4-4): such a slot's
// accumulator holds another table entry, so its error is whole table steps Q/(2p) and measures the table, not the noise.
Probe& blind_rotation_probe() { return get_probe("blind rotation", "blind_rotation", "sqrt(bracket)", 0.85, 1.05); }

// The [blind rotation] error of every slot k < n, in slot order (the probe's samples of one trial)
std::vector<int64_t> blind_rotation_errors(AmortizedScheme& scheme, const uint64_t* acc, const Poly& expected, uint64_t p,
                                           uint64_t offset)
{
    const int64_t QQ = static_cast<int64_t>(Q);
    const Poly& fa = scheme.get_acc_sk();
    std::vector<int64_t> fq(N);   // f_Q, centred
    for( size_t i=0; i<N; i++ ) fq[i] = fa[i]>Q/2 ? static_cast<int64_t>(fa[i]) - QQ : static_cast<int64_t>(fa[i]);
    offset %= Q;
    std::vector<uint64_t> c(N);
    std::vector<int64_t> errs(n);
    for( size_t k=0; k<n; k++ ) {
        scheme.get_engine_Q().ComputeInverse(c.data(), acc + k*N, 1, 1);
        for( auto& v : c ) { v += offset; if( v>=Q ) v -= Q; }
        // (c f_Q)_0 = c_0 f_Q[0] - sum_{i>=1} c_{N-i} f_Q[i] (negacyclic)
        __int128 a = static_cast<__int128>(c[0])*fq[0];
        for( size_t i=1; i<N; i++ ) a -= static_cast<__int128>(c[N-i])*fq[i];
        a %= static_cast<__int128>(Q);
        if( a<0 ) a += Q;
        const int64_t centre = static_cast<int64_t>((Q*expected[k] + p) / (2*p));
        int64_t e = (static_cast<int64_t>(a) - centre) % QQ;
        if( e<0 ) e += QQ;
        if( e>QQ/2 ) e -= QQ;
        errs[k] = e;
    }
    return errs;
}

void record_blind_rotation(AmortizedScheme& scheme, const uint64_t* acc, const Poly& expected, uint64_t p, uint64_t offset)
{
    blind_rotation_probe().record(blind_rotation_errors(scheme, acc, expected, p, offset));
}

// R4-3: the bootstrap of a NAND trial (expected: the NAND output bits). P2 builds run it as blind_rotate_p2, the [blind
// rotation] probe and finalize_ntt with the binary offset: bootstrapping()'s own calls, so the output is bit-identical;
// every other build calls bootstrapping()
template <typename Scheme>
Poly nand_bootstrap(Scheme& scheme, Poly& ct, const Poly& expected)
{
#if defined(BLIND_ROTATION_P2)
    if constexpr( std::is_same_v<Scheme, AmortizedScheme> ) {
        BootContext& ctx = scheme.context();
        const uint64_t* acc = scheme.blind_rotate_p2(ctx, ct);
        record_blind_rotation(scheme, acc, expected, 2, scheme.nand_offset());
        return scheme.finalize_ntt(ctx, acc, scheme.nand_offset());
    } else {
        (void)expected;
        return scheme.bootstrapping(ct);
    }
#else
    (void)expected;
    return scheme.bootstrapping(ct);
#endif
}

// P3-A: error of the switch, phase under f_s of the switched ciphertext minus the phase under F
inline void record_two_key_noise(AmortizedScheme& scheme, Poly& ct)
{
    if( !scheme.two_key() ) return;
    Poly sw = scheme.key_switch_to_sparse(ct);
    auto a = scheme.phase_bs(sw);
    auto b = scheme.phase(ct);
    std::vector<int64_t> errs(n);
    const int64_t qq = static_cast<int64_t>(q);
    for( size_t i=0; i<n; i++ ) {
        int64_t e = (static_cast<int64_t>(a[i]) - static_cast<int64_t>(b[i])) % qq;
        if( e >  qq/2 ) e -= qq;
        if( e < -qq/2 ) e += qq;
        errs[i] = e;
    }
    two_key_probe().record(errs);
}

template <typename Scheme>
std::vector<int64_t> compute_signed_noise(Scheme& scheme, Poly& c, const Poly& m, uint64_t q, uint64_t delta)
{
    auto r = scheme.phase(c);
    const size_t n = r.size();
    std::vector<int64_t> errs(n);
    int64_t half_q = static_cast<int64_t>(q / 2);

    for( size_t i=0; i<n; i++ ) {
        int64_t r_i  = static_cast<int64_t>(r[i]);
        int64_t m_i  = static_cast<int64_t>(m[i]);
        int64_t e_i  = r_i-static_cast<int64_t>(delta)*m_i;
        e_i %= static_cast<int64_t>(q);
        if( e_i> half_q ) e_i -= static_cast<int64_t>(q);
        if( e_i<-half_q ) e_i += static_cast<int64_t>(q);
        errs[i] = e_i;
    }
    return errs;
}

// R4-0: measured output noise against this build's model sigma s = sqrt(E_out): S samples,
// mean / s, r = rms / s with its standard error r / sqrt(2S), and this build's p_fail formula
// evaluated at the measured rms
struct NoiseRatio {
    size_t S = 0;
    double mean = 0, r = 0, se = 0, log2_p = 0;
};

NoiseRatio noise_ratio(const NoiseStats& s, const noise::Budget& model)
{
    const double sm = std::sqrt(model_E_out(model));
    NoiseRatio x;
    x.S      = s.count();
    x.mean   = s.mean()/sm;
    x.r      = s.rms()/sm;
    x.se     = x.S ? x.r/std::sqrt(2.0*static_cast<double>(x.S)) : 0.0;
    x.log2_p = model_log2_pfail(model, s.rms()*s.rms(), LUT_KAPPA_V);   // R4-4: the claimed event (a sum of kappa outputs)
    return x;
}

// R4-0: the ratio r (actual sigma / model sigma) at which this build's p_fail formula reaches 2^claim. R4-4: the
// formula of the claimed event, a sum of kappa outputs (LUT_KAPPA), assuming independent outputs
double ratio_at_claim(const noise::Budget& model, double claim)
{
    const double E = model_E_out(model);
    auto lp = [&](double r) { return model_log2_pfail(model, r*r*E, LUT_KAPPA_V); };
    double lo = 0.0, hi = 1.0;
    if( lp(lo) > claim ) return 0.0;   // the terms that do not scale with E_out alone exceed the claim
    while( lp(hi) <= claim && hi < 1e6 ) hi *= 2.0;
    for( int it=0; it<200; it++ ) {
        const double mid = 0.5*(lo+hi);
        (lp(mid) <= claim ? lo : hi) = mid;
    }
    return lo;
}

// R4-0: added after "this key set: ...": the key set against this build's model
void print_key_ratio(const NoiseStats& key_stats, const noise::Budget* model)
{
    stats_bootstrap_key.push_back(key_stats);
    if( !model ) return;
    const auto x = noise_ratio(key_stats, *model);
    printf("  this key set: S=%zu, mean / model sigma %+.4f, r = rms / model sigma %.4f (SE %.4f); p_fail at the measured rms 2^%.1f\n",
           x.S, x.mean, x.r, x.se, x.log2_p);
}

#ifdef P_FAIL_CLAIM
// R4 final (F4): the claim gate's verdict, shared by the [claim] line and BITID fail.claim.pass. The pooled SE
// r / sqrt(2S) treats the S samples as independent, but the output error has a mean that depends on the key set, so
// r also varies from key set to key set: at the presets sd(r_k) / sqrt(16) = 0.0019-0.0025 against a pooled SE of
// 0.0011-0.0012 [M, S4a stats.md 5]. With K >= 4 key sets the gate takes the spread of the per-key ratios r_k =
// rms_k / model sigma into account: SE_keys = sd(r_k) / sqrt(K) (sd with K - 1) and SE_gate = max(SE, SE_keys); with
// fewer key sets SE_gate = SE (bitid's rows run 2 key sets: their lines do not change). Coverage: with the SE from the
// sd of K key sets, r + 2 SE_gate is a one-sided bound of coverage P(T_{K-1} <= 2) = 0.968 / 0.957 / 0.930 at K = 16 /
// 8 / 4 (normal: 0.977) [Exact, numerical t CDF]; the max with r / sqrt(2S) keeps a small K from a too small SE.
const size_t CLAIM_MIN_KEYS = 4;
struct ClaimGate {
    size_t K = 0;              // key sets
    bool keys = false;         // K >= CLAIM_MIN_KEYS: SE_keys is computed and enters SE_gate
    double r_max = 0;          // ratio_at_claim()
    double se = 0;             // pooled r / sqrt(2S)
    double se_keys = 0;        // sd(r_k) / sqrt(K), 0 without `keys`
    double se_gate = 0;        // max(se, se_keys) with `keys`, else se
    double bound = 0;          // r + 2 SE_gate
    bool pass = false;         // bound <= r_max
};

ClaimGate claim_gate(const noise::Budget& model, const NoiseRatio& pooled)
{
    ClaimGate g;
    g.K       = stats_bootstrap_key.size();
    g.keys    = g.K>=CLAIM_MIN_KEYS;
    g.r_max   = ratio_at_claim(model, P_FAIL_CLAIM);
    g.se      = pooled.se;
    g.se_gate = pooled.se;
    if( g.keys ) {
        std::vector<double> r;
        double sum = 0;
        for( const auto& s : stats_bootstrap_key ) {
            r.push_back(noise_ratio(s, model).r);
            sum += r.back();
        }
        const double K = static_cast<double>(g.K), mean = sum/K;
        double ss = 0;
        for( const double v : r ) ss += (v-mean)*(v-mean);
        g.se_keys = std::sqrt(ss/(K-1.0))/std::sqrt(K);
        g.se_gate = std::max(g.se, g.se_keys);
    }
    g.bound = pooled.r + 2.0*g.se_gate;
    g.pass  = g.bound <= g.r_max;
    return g;
}

// R4-0: claim gate. r_max is the ratio at which this build's p_fail formula reaches 2^claim; the
// pooled measurement passes iff r + 2 SE_gate <= r_max (claim_gate(); SE_gate = SE below 4 key sets);
// a key set is flagged when r_k - 2 SE_k > r_max.
void print_claim_gate(const noise::Budget& model, const NoiseRatio& pooled)
{
    const ClaimGate g = claim_gate(model, pooled);
    const double r_max = g.r_max;
    const bool pass = g.pass;
    printf("[claim] P_FAIL_CLAIM: p_fail <= 2^%d; this build's formula reaches it at r = rms / model sigma = %.4f "
           "(r_max; the model itself, r = 1, gives 2^%.1f)\n", P_FAIL_CLAIM, r_max, model_log2_pfail(model, model_E_out(model), LUT_KAPPA_V));
    if( g.keys ) {   // R4 final (F4): both standard errors; the verdict stays at the end of the line
        printf("%s[claim] pooled: r + 2 SE_gate = %.4f + 2 x %.4f = %.4f %s r_max %.4f (SE_gate = max(SE = r / sqrt(2S) = %.4f, "
               "SE over keys = sd(r_k) / sqrt(%zu) = %.4f)): %s%s\n", pass ? GREEN : RED, pooled.r, g.se_gate, g.bound,
               pass ? "<=" : ">", r_max, g.se, g.K, g.se_keys, pass ? "PASS" : "FAIL", RESET);
    } else {
        printf("%s[claim] pooled: r + 2 SE = %.4f + 2 x %.4f = %.4f %s r_max %.4f: %s%s\n", pass ? GREEN : RED,
               pooled.r, pooled.se, g.bound, pass ? "<=" : ">", r_max, pass ? "PASS" : "FAIL", RESET);
    }
    std::string flagged;
    for( size_t k=0; k<stats_bootstrap_key.size(); k++ ) {
        const auto x = noise_ratio(stats_bootstrap_key[k], model);
        if( x.r - 2.0*x.se > r_max ) {
            char buf[96];
            snprintf(buf, sizeof(buf), "%skey set %zu (r %.4f, SE %.4f)", flagged.empty() ? "" : ", ", k+1, x.r, x.se);
            flagged += buf;
        }
    }
    printf("%s[claim] key sets with r - 2 SE > r_max: %s%s\n", flagged.empty() ? "" : RED,
           flagged.empty() ? "none" : flagged.c_str(), flagged.empty() ? "" : RESET);
}
#endif

void print_failure_summary(double threshold, const noise::Budget* model, size_t keys);

template <typename Scheme>
void failure_test(Scheme& scheme, size_t TRIALS, double threshold, const noise::Budget* model=nullptr,
                  bool summary=true, size_t keys=1)
{
    NoiseStats key_stats;   // this key set only
    uint64_t delta_q   = (q+2) / 4;
    uint64_t delta_Q   = (Q+2) / 4;
    uint64_t delta_evk = (5*q+4) / 8;

    Poly gt(n,q);
    for( size_t i=0; i<TRIALS; i++ ) {
        Poly pt_a = generate_random_binary(n, q);
        Poly pt_b = generate_random_binary(n, q);

        auto ct_a  = scheme.encrypt(pt_a, delta_q);
        auto ct_b  = scheme.encrypt(pt_b, delta_q);

        auto err_fresh = compute_signed_noise(scheme, ct_a, pt_a, q, delta_q);
        stats_fresh.record_vector(err_fresh);
        for( auto e:err_fresh ) stats_fresh.track_failure(e, threshold);

        auto out = scheme.nand(ct_a, ct_b);
        if constexpr( std::is_same_v<Scheme, AmortizedScheme> ) record_two_key_noise(scheme, out);
        for( size_t j=0; j<n; j++ ) gt[j] = (pt_a[j]+pt_b[j])<2 ? 1 : 0;
        auto bs  = nand_bootstrap(scheme, out, gt);   // R4-3: P2 builds record [blind rotation] on the way
        failure_hash.add(bs);

        auto err_bs = compute_signed_noise(scheme, bs, gt, q, delta_q);
        stats_bootstrap.record_vector(err_bs);
        key_stats.record_vector(err_bs);
        for( auto e:err_bs ) stats_bootstrap.track_failure(e, threshold);
        if constexpr( std::is_same_v<Scheme, AmortizedScheme> ) record_ext_ks_pipeline(scheme, i);   // R4-1

        if( (i+1)%100 == 0 ) {
            printf("  trial %lu/%lu\n", i+1, TRIALS);
        }
    }
    printf("  this key set: %zu samples, mean %.1f, sigma %.1f, rms %.1f\n",
           key_stats.count(), key_stats.mean(), key_stats.sigma(), key_stats.rms());
    print_key_ratio(key_stats, model);
    if( !summary ) return;
    print_failure_summary(threshold, model, keys);
}

void print_failure_summary(double threshold, const noise::Budget* model, size_t keys)
{
    printf("\n=== Empirical noise (%zu samples, %zu key set%s; pooled) ===\n", stats_bootstrap.count(), keys, keys>1 ? "s" : "");
    if( keys==1 ) printf("(one key set: the mean and the Gaussian p_fail describe this key; pool several with -DFAIL_KEYS=k)\n");
    stats_fresh.print    ("fresh    ", threshold);
    stats_bootstrap.print("bootstrap", threshold);
    if( model ) {
        // the model's E_out is the variance over keys and data: compare it with the RMS error
        // (sigma around the mean plus the key-dependent mean)
        const double r = stats_bootstrap.rms();
        printf("[bootstrap] measured rms / model sigma: paper %.3f, corrected %.3f, P2 %.3f%s\n",
               r/std::sqrt(model->E_paper), r/std::sqrt(model->E_corrected), r/std::sqrt(model->E_p2),
#if defined(BLIND_ROTATION_P2)
               "  (this build: P2)"
#else
               "  (this build: 1-bit CMux; compare with corrected)"
#endif
               );

        // R4-0: against this build's model, per key set and pooled, and the model sanity band
        const auto x = noise_ratio(stats_bootstrap, *model);
        printf("[bootstrap] this build's model: sigma %.1f, p_fail 2^%.1f; pooled S=%zu: mean / model sigma %+.4f, "
               "r = rms / model sigma %.4f (SE %.4f); p_fail at the measured rms 2^%.1f\n",
               std::sqrt(model_E_out(*model)), model_log2_pfail(*model, model_E_out(*model), LUT_KAPPA_V), x.S, x.mean, x.r, x.se, x.log2_p);
        double kmin = INFINITY, kmax = -INFINITY;
        for( const auto& s : stats_bootstrap_key ) {
            const double rk = noise_ratio(s, *model).r;
            kmin = std::min(kmin, rk);
            kmax = std::max(kmax, rk);
        }
        printf("[bootstrap] per key set: r from %.4f to %.4f over %zu key set%s\n", kmin, kmax,
               stats_bootstrap_key.size(), stats_bootstrap_key.size()>1 ? "s" : "");
        // R4-4: the raised key switch leaves per-key offsets of at most 0.03 sigma, so its key band is narrower. With
        // the key switch at q the per-key band is informational (R4-4 review, tail run T1): a key set's offset from the
        // key switch at q (base-B_q digits of mean -1/2, a mean that varies over the output slots) is not in the model,
        // so one key set's r can leave any fixed band without a model error (T1: r 1.18 at a mean of -0.34 sigma; the
        // [ext KS] probe is informational at q for the same reason). The pooled band, the model's own scope (E_out is
        // the variance over keys and data), stays the verdict. Raised builds print the same line as before.
        const double key_lo  = model->q_ks ? BAND_KEY_LO_RAISED : BAND_KEY_LO;
        const bool pooled_in = x.r>=BAND_POOLED_LO && x.r<=BAND_POOLED_HI;
        const bool keys_in   = kmin>=key_lo && kmax<=BAND_KEY_HI;
        const bool band_ok   = pooled_in && (keys_in || !model->q_ks);
        printf("%s[bootstrap] model sanity band (checks the model, not a p_fail claim): pooled r in [%.2f, %.2f] %s; "
               "every key set's r in [%.2f, %.2f]%s %s%s%s\n", band_ok ? "" : RED,
               BAND_POOLED_LO, BAND_POOLED_HI, pooled_in ? "yes" : "NO", key_lo, BAND_KEY_HI,
               model->q_ks ? " (raised key switch)" : "", keys_in ? "yes" : "NO",
               model->q_ks ? "" : " (informational with the key switch at q: its per-key offset is not in the model)",
               band_ok ? "" : RESET);
#ifdef P_FAIL_CLAIM
        print_claim_gate(*model, x);
#endif
    }

    // probes (R4-0): the two-key switch keeps its line; per key set and the band are added
    for( const auto& p : probes ) {
        if( !p.pooled.count() || !model ) continue;
        const double r = p.pooled.rms()/p.model_sigma;
        const std::string head = "[" + p.name + "]" + (p.what.empty() ? "" : " " + p.what);   // R4-1: "[ext KS] pipeline"
        printf("%s%s count=%zu  mean=%.2f  sigma=%.2f  rms=%.2f  max|err|=%.0f; rms / model %s = %.3f\n",
               head.c_str(), p.what.empty() ? "" : ":", p.pooled.count(), p.pooled.mean(), p.pooled.sigma(), p.pooled.rms(),
               p.pooled.max_abs(), p.model_label.c_str(), r);
        for( size_t k=0; k<p.per_key.size(); k++ ) {
            const auto& s = p.per_key[k];
            printf("%s%s key set %zu: count=%zu  mean=%.2f  sigma=%.2f  rms=%.2f; mean / model %+.4f, rms / model %.4f\n",
                   head.c_str(), p.what.empty() ? "" : ",", k+1, s.count(), s.mean(), s.sigma(), s.rms(),
                   s.mean()/p.model_sigma, s.rms()/p.model_sigma);
        }
        if( !p.no_band.empty() ) {   // R4-1: informational probe, no verdict
            printf("%s: no model sanity band (%s)\n", head.c_str(), p.no_band.c_str());
            continue;
        }
        const bool in = r>=p.band_lo && r<=p.band_hi;
        printf("%s%s model sanity band for rms / model: [%.2f, %.2f] %s%s\n", in ? "" : RED, head.c_str(),
               p.band_lo, p.band_hi, in ? "inside" : "OUTSIDE", in ? "" : RESET);
    }
#if defined(LEGACY_BOOTSTRAP)
    if( model ) printf("[ext KS] pipeline: skipped (LEGACY_BOOTSTRAP: the original path does not go through finalize_ntt())\n");
#endif

    printf("\n--- Empirical failure rates ---\n");
    printf("fresh    : %zu/%zu = %.3e\n",
        stats_fresh.failures(),
        stats_fresh.total_fail_checks(),
        stats_fresh.pr_fail_empirical());

    printf("bootstrap: %zu/%zu = %.3e\n",
        stats_bootstrap.failures(),
        stats_bootstrap.total_fail_checks(),
        stats_bootstrap.pr_fail_empirical());
}

#if MSG_BITS > 1
// P3-C: error of a ciphertext of m in Z_p (phase centre round(q m/(2p)))
std::vector<int64_t> lut_noise(AmortizedScheme& scheme, Poly& c, const Poly& m, uint64_t p)
{
    auto r = scheme.phase(c);
    std::vector<int64_t> errs(n);
    const int64_t qq = static_cast<int64_t>(q);
    for( size_t i=0; i<n; i++ ) {
        const int64_t centre = static_cast<int64_t>((q*m[i] + p) / (2*p));
        int64_t e = (static_cast<int64_t>(r[i]) - centre) % qq;
        if( e >  qq/2 ) e -= qq;
        if( e < -qq/2 ) e += qq;
        errs[i] = e;
    }
    return errs;
}

size_t lut_wrong = 0, lut_outputs = 0, lut_restarts = 0;
// R4-4: wrong outputs that are misread inputs (|e| >= 1.5 q/(4p)), and per key set the trials that read a chained
// input (the previous trial's output: not the key set's first trial, and the previous trial had no wrong output)
size_t lut_misreads = 0;
std::vector<size_t> lut_chained_key;

// R4-4: one count against its expected Poisson count lambda: inside the exact equal-tailed 99% interval (the
// 95% interval and count / lambda are printed too), or 0 when lambda < 2^-10. Prints the tail of the line.
bool print_poisson_verdict(size_t count, double lambda)
{
    const bool tiny = !(lambda >= std::exp2(-10.0));
    char ratio[32];
    if( lambda>0 ) snprintf(ratio, sizeof(ratio), "%.3f", static_cast<double>(count)/lambda);
    else           snprintf(ratio, sizeof(ratio), "-");
    if( tiny ) {
        const bool pass = count==0;
        printf("count / lambda = %s (lambda < 2^-10: no failure allowed): %s\n", ratio, pass ? "PASS" : "FAIL");
        return pass;
    }
    const auto [lo, hi]     = noise::poisson_interval(lambda, 0.005);
    const auto [lo95, hi95] = noise::poisson_interval95(lambda);
    const bool pass = count>=lo && count<=hi;
    printf("count / lambda = %s; Poisson 99%% interval [%llu, %llu] (95%%: [%llu, %llu]): %s\n", ratio,
           static_cast<unsigned long long>(lo), static_cast<unsigned long long>(hi), static_cast<unsigned long long>(lo95),
           static_cast<unsigned long long>(hi95), pass ? "PASS" : "FAIL");
    return pass;
}

// R4-3: the bootstrap of a LUT trial (expected: the table's values of the slots' messages). P2 builds run it as
// blind_rotate_p2 (with bootstrapping_lut's check of the table), the [blind rotation] errors of the n slots (returned in
// br_errs: failure_test_lut records them after its misread split) and finalize_ntt with the table's offset:
// bootstrapping_lut()'s own calls, so the output is bit-identical; other builds call bootstrapping_lut() and return
// br_errs empty
Poly lut_bootstrap(AmortizedScheme& scheme, Poly& ct, const AmortizedScheme::Lut& lut, const Poly& expected,
                   std::vector<int64_t>& br_errs)
{
#if defined(BLIND_ROTATION_P2)
    BootContext& ctx = scheme.context();
    const uint64_t* acc = scheme.blind_rotate_p2(ctx, ct, lut);
    br_errs = blind_rotation_errors(scheme, acc, expected, lut.p, lut.offset);
    return scheme.finalize_ntt(ctx, acc, lut.offset);
#else
    (void)expected;
    br_errs.clear();
    return scheme.bootstrapping_lut(ct, lut);
#endif
}

// R4-4: the wrong outputs of the chain, split by event, each against its own expected Poisson count (the tail
// runs of design_presets 2.8). An output-decryption failure is the output's own error leaving the half box
// t = q/(4p): lambda_dec = sum over key sets of N_k P(|X_k| > t), X_k ~ N(mean_k, sigma_k^2) the key set's
// measured (misread-free) output error. A misread input is a chained input that the bootstrap read as another
// message (its output encrypts another table entry, |e| >= 1.5 t): lambda_mis = n sum over key sets of
// c_k P(|X_k + Z| > t | |X_k| <= t), c_k the key set's chained trials, Z^2 = E_round + V_2k (the measured two-key
// switch, 0 with one key). Misread outputs are kept out of every statistic (their error measures the table, not
// the noise).
// With the external key switch at q (model.q_ks = 0) one key set's errors are not one Gaussian (R4-4 review, tail
// run T1): the key switch's per-key offset varies over the output slots, so a key set's errors are a mixture over
// the slots, lighter-tailed than N(mean_k, sigma_k^2) (T1: 253 output-decryption failures against 324 from the
// per-key Gaussians and 249 from the pooled one; pooled excess kurtosis 0.011 measured, 0.090 implied by the
// per-key Gaussians). The decryption count, whose exposure N_k is about the same in every key set, is then judged
// against the pooled (misread-free) Gaussian, the model's own scope (E_out is the variance over keys and data; over
// random keys a slot's offset is a sum of many key-switch errors, close to Gaussian); the per-key sum is printed for
// information (design_presets 2.8 asked for N p(measured rms), a pooled rule, in the first place). The
// misread count stays per key set in both modes: its exposure c_k depends on the key set's restarts (a wide key
// set restarts often), which the pooled moments would not see (T1: 12.4 per key, 22.1 pooled, 17 counted).
void print_lut_tails(const noise::Budget& model)
{
    const double t = static_cast<double>(q)/(4.0*static_cast<double>(model.p));
    const Probe* tkp = find_probe("two-key switch");
    const double V_2k = (tkp && tkp->pooled.count()>0) ? tkp->pooled.rms()*tkp->pooled.rms() : 0.0;
    const double sz2 = model.E_round + V_2k;
    double lambda_dec = 0, lambda_mis = 0;
    size_t chained = 0;
    for( size_t k=0; k<stats_bootstrap_key.size(); k++ ) {
        const NoiseStats& s = stats_bootstrap_key[k];
        const size_t c_k = k<lut_chained_key.size() ? lut_chained_key[k] : 0;
        chained += c_k;
        lambda_dec += static_cast<double>(s.count())*noise::lut_dec_prob(s.mean(), s.sigma(), t);
        if( c_k ) lambda_mis += static_cast<double>(n)*static_cast<double>(c_k)*noise::lut_misread_prob(s.mean(), s.sigma(), std::sqrt(sz2), t);
    }
    const size_t trials = lut_outputs/n;
    const size_t dec_fail = lut_wrong - lut_misreads;
    printf("[LUT] wrong outputs %zu of %zu: %zu output-decryption failures and %zu misread inputs (|e| >= 1.5 q/(4p): the "
           "bootstrap read a chained input as another message; kept out of every statistic above); %zu of %zu trials read a "
           "chained input\n", lut_wrong, lut_outputs, dec_fail, lut_misreads, chained, trials);
    bool pass_dec = false;
    if( model.q_ks ) {
        printf("[LUT] output decryption: %zu failures; lambda_dec = sum over key sets of N_k P(|X_k| > q/(4p)), X_k ~ N(mean_k, "
               "sigma_k^2) measured = %.3g (2^%.1f); ", dec_fail, lambda_dec, std::log2(lambda_dec));
        pass_dec = print_poisson_verdict(dec_fail, lambda_dec);
    } else {
        // R4-4 review (tail run T1): the key switch at q, the pooled Gaussian
        const double lambda_pool = static_cast<double>(stats_bootstrap.count())
                                 * noise::lut_dec_prob(stats_bootstrap.mean(), stats_bootstrap.sigma(), t);
        printf("[LUT] output decryption: %zu failures; lambda_dec = N P(|X| > q/(4p)), X ~ N(mean, sigma^2) of the pooled "
               "measured errors (key switch at q) = %.3g (2^%.1f); ", dec_fail, lambda_pool, std::log2(lambda_pool));
        pass_dec = print_poisson_verdict(dec_fail, lambda_pool);
        if( stats_bootstrap_key.size()>1 ) {
            char ratio[32];
            if( lambda_dec>0 ) snprintf(ratio, sizeof(ratio), "%.3f", static_cast<double>(dec_fail)/lambda_dec);
            else               snprintf(ratio, sizeof(ratio), "-");
            printf("[LUT] output decryption per key set (informational with the key switch at q: a key set's errors are a "
                   "mixture over the output slots, lighter-tailed than one Gaussian): sum over key sets of N_k P(|X_k| > "
                   "q/(4p)), X_k ~ N(mean_k, sigma_k^2) = %.3g (2^%.1f); count / lambda = %s\n", lambda_dec,
                   std::log2(lambda_dec), ratio);
        }
    }
    printf("[LUT] misread inputs: %zu; lambda_mis = n x sum over chained trials of P(|X_k + Z| > q/(4p) | |X_k| <= q/(4p)), "
           "Z^2 = E_round + V_2k(measured) = %.4g: %.3g (2^%.1f); ", lut_misreads, sz2, lambda_mis, std::log2(lambda_mis));
    const bool pass_mis = print_poisson_verdict(lut_misreads, lambda_mis);
    const bool pass = pass_dec && pass_mis;
    printf("%s[LUT] wrong outputs: %s (each count inside its exact Poisson 99%% interval; 0 where lambda < 2^-10)%s\n",
           pass ? "" : RED, pass ? "PASS" : "FAIL", pass ? "" : RESET);
}

// P3-C: a chain of LUT bootstraps. From the second trial on, the input is the previous output, so
// every bootstrap but the first reads bootstrapped noise, as in a real circuit. Random
// permutations keep the messages uniform; every output is decrypted and checked (a wrong output
// restarts the chain from a fresh encryption, so one failure does not spread).
void failure_test_lut(AmortizedScheme& scheme, size_t TRIALS, double threshold, const noise::Budget* model,
                      bool summary, size_t keys)
{
    NoiseStats key_stats;   // this key set only
    const uint64_t p = scheme.message_modulus();
    const uint64_t delta_m = AmortizedScheme::msg_delta(q, p);

    auto fresh = [&](Poly& msg, Poly& ct) {
        msg = generate_random_message(n, q, p);
        ct  = scheme.encrypt(msg, delta_m);
        auto err_fresh = lut_noise(scheme, ct, msg, p);
        stats_fresh.record_vector(err_fresh);
        for( auto e:err_fresh ) stats_fresh.track_failure(e, threshold);
    };
    Poly msg(n, q), ct(n, q), gt(n, q);
    fresh(msg, ct);
    const double misread_at = 1.5*static_cast<double>(q)/(4.0*static_cast<double>(p));   // R4-4: 1.5 q/(4p)
    bool chained_input = false;   // R4-4: this trial reads the previous trial's output
    size_t chained = 0;           // R4-4: trials of this key set that read a chained input
    for( size_t i=0; i<TRIALS; i++ ) {
        const auto lut = scheme.make_lut(random_lut_table(p, true));
        record_two_key_noise(scheme, ct);
        for( size_t j=0; j<n; j++ ) gt[j] = lut.table[msg[j]];
        std::vector<int64_t> br_errs;   // R4-3: the [blind rotation] errors of the n slots (P2 builds; else empty)
        Poly bs = lut_bootstrap(scheme, ct, lut, gt, br_errs);
        failure_hash.add(bs);

        auto err_bs = lut_noise(scheme, bs, gt, p);
        // R4-4: a wrong output with |e| >= 1.5 q/(4p) is a misread input (the bootstrap read this trial's chained
        // input as another message, so the output encrypts another table entry and e measures the table, not the
        // noise): it is counted apart and kept out of the statistics, the [blind rotation] probe included (its
        // accumulator holds the other entry). A trial without a misread records err_bs and the probe's errors
        // exactly as before (same samples, same order).
        auto dec = scheme.decrypt_msg(bs, p);
        size_t wrong = 0, misread = 0;
        for( size_t j=0; j<n; j++ ) {
            if( dec[j]==gt[j] ) continue;
            ++wrong;
            if( std::abs(static_cast<double>(err_bs[j])) >= misread_at ) ++misread;
        }
        if( misread ) {
            std::vector<int64_t> kept, kept_br;   // the probe's errors leave with the same slots
            kept.reserve(n - misread);
            kept_br.reserve(br_errs.size());
            for( size_t j=0; j<n; j++ ) {
                if( dec[j]!=gt[j] && std::abs(static_cast<double>(err_bs[j])) >= misread_at ) continue;
                kept.push_back(err_bs[j]);
                if( j<br_errs.size() ) kept_br.push_back(br_errs[j]);
            }
            err_bs.swap(kept);
            br_errs.swap(kept_br);
        }
#if defined(BLIND_ROTATION_P2)
        blind_rotation_probe().record(br_errs);   // R4-3; still before [ext KS] (record_ext_ks_pipeline): same probe order
#endif
        stats_bootstrap.record_vector(err_bs);
        key_stats.record_vector(err_bs);
        for( auto e:err_bs ) stats_bootstrap.track_failure(e, threshold);

        if( chained_input ) ++chained;
        lut_wrong += wrong;
        lut_misreads += misread;
        lut_outputs += n;
        if( wrong ) { ++lut_restarts; fresh(msg, ct); }
        else        { msg = gt; ct = bs; }
        chained_input = (wrong==0);   // the next trial reads this output
        record_ext_ks_pipeline(scheme, i);   // R4-1

        if( (i+1)%100 == 0 ) {
            printf("  trial %lu/%lu\n", i+1, TRIALS);
        }
    }
    printf("  this key set: %zu samples, mean %.1f, sigma %.1f, rms %.1f\n",
           key_stats.count(), key_stats.mean(), key_stats.sigma(), key_stats.rms());
    print_key_ratio(key_stats, model);
    lut_chained_key.push_back(chained);   // R4-4: next to the key set's statistics (print_key_ratio)
    if( !summary ) return;
    print_failure_summary(threshold, model, keys);
    if( model ) {
        // measured output rms, the rounding to Z_2N (model) and, with two keys, the measured switch noise
        noise::Budget b = *model;
        const Probe* tkp = find_probe("two-key switch");
        const bool tk = tkp && tkp->pooled.count()>0;
        b.V_2k = tk ? tkp->pooled.rms()*tkp->pooled.rms() : 0.0;
        const double r = stats_bootstrap.rms();
        char kappa_txt[80] = "";   // R4-4: LUT_KAPPA other than 1 or 2
        if( LUT_KAPPA_V!=1.0 && LUT_KAPPA_V!=2.0 ) {
            snprintf(kappa_txt, sizeof(kappa_txt), ", 2^%.1f in a sum of %g (LUT_KAPPA)", noise::log2_pfail_lut(b, r*r, q, LUT_KAPPA_V),
                     LUT_KAPPA_V);
        }
        printf("[LUT] p_fail from the measured rms (+ rounding to Z_2N%s): 2^%.1f alone, 2^%.1f in a sum of two%s\n",
               tk ? " + measured two-key switch" : "",
               noise::log2_pfail_lut(b, r*r, q, 1.0), noise::log2_pfail_lut(b, r*r, q, 2.0), kappa_txt);
#ifdef LUT_KAPPA
        if( LUT_KAPPA_V!=1.0 ) {   // R4-4 (critique_feasibility 6.5)
            printf("[LUT] LUT_KAPPA=%g: this chain reads single outputs (kappa = 1): the wrong-output counts and their lambdas use "
                   "kappa = 1; r does not depend on kappa; the claim gate and the \"p_fail at the measured rms\" lines apply the "
                   "kappa formula to the measured rms (independent outputs assumed)\n", LUT_KAPPA_V);
        }
#endif
    }
    printf("LUT outputs decrypted to the wrong value: %zu/%zu (chain restarted %zu times)\n",
           lut_wrong, lut_outputs, lut_restarts);
    if( model ) print_lut_tails(*model);
}
#endif

// R4-0: FAILURE_HASH and the statistics, machine-readable (scripts/bitid.sh)
void print_failure_bitid(const noise::Budget* model)
{
    printf("FAILURE_HASH %016llx\n", static_cast<unsigned long long>(failure_hash.h));
    char hex[17];
    snprintf(hex, sizeof(hex), "%016llx", static_cast<unsigned long long>(failure_hash.h));
    bitid_s("failure_hash", hex);
    bitid_u("fail.key_sets", stats_bootstrap_key.size());
    bitid_stats("fail.fresh", stats_fresh);
    bitid_u("fail.fresh.failures", stats_fresh.failures());
    bitid_stats("fail.pooled", stats_bootstrap);
    bitid_u("fail.pooled.failures", stats_bootstrap.failures());
    bitid_u("fail.pooled.checks", stats_bootstrap.total_fail_checks());
    for( size_t k=0; k<stats_bootstrap_key.size(); k++ ) bitid_stats("fail.key" + std::to_string(k+1), stats_bootstrap_key[k]);
    if( model ) {
        const auto x = noise_ratio(stats_bootstrap, *model);
        bitid_f("fail.model_sigma", std::sqrt(model_E_out(*model)));
        bitid_f("fail.pooled.r", x.r);
        bitid_f("fail.pooled.se", x.se);
        bitid_f("fail.pooled.log2_pfail_measured", x.log2_p);
#ifdef P_FAIL_CLAIM
        const ClaimGate g = claim_gate(*model, x);   // R4 final (F4): the [claim] line's verdict
        bitid_f("fail.claim.r_max", g.r_max);
        if( g.keys ) {   // only with >= 4 key sets: bitid's rows (2 key sets) keep their lines
            bitid_f("fail.claim.se_keys", g.se_keys);
            bitid_f("fail.claim.se_gate", g.se_gate);
        }
        bitid_u("fail.claim.pass", g.pass ? 1 : 0);
#endif
    }
    for( const auto& p : probes ) {
        if( !p.pooled.count() ) continue;
        bitid_stats("probe." + p.id + ".pooled", p.pooled);
        for( size_t k=0; k<p.per_key.size(); k++ ) bitid_stats("probe." + p.id + ".key" + std::to_string(k+1), p.per_key[k]);
        if( p.model_sigma>0 ) {   // R4-1
            bitid_f("probe." + p.id + ".model_sigma", p.model_sigma);
            bitid_f("probe." + p.id + ".r", p.pooled.rms()/p.model_sigma);
        }
    }
#if MSG_BITS > 1
    bitid_u("fail.lut.wrong", lut_wrong);
    bitid_u("fail.lut.outputs", lut_outputs);
    bitid_u("fail.lut.restarts", lut_restarts);
#endif
}

#ifndef FAIL_KEYS
#define FAIL_KEYS 1
#endif

// FAIL_TRIALS trials split over FAIL_KEYS freshly generated key sets; statistics are pooled.
// The output error has a fixed mean per key set, so pooling several keys estimates the model's
// E_out (variance over keys and data) better than many trials on one key.
void failure_amortized_test(size_t TRIALS, double threshold) {
    printf("\n\n%s%s%s\n", BOLD_CYAN, "Experiment: Failure Probability (Amortized)", RESET);

    const size_t keys = std::max<size_t>(1, std::min<size_t>(FAIL_KEYS, TRIALS));
    noise::Budget last_model{};
    for( size_t k=0; k<keys; k++ ) {
        AmortizedScheme scheme;
        fail_key = k;
        keygen_amortized(scheme);

        if( k==0 ) print_parameter_report(scheme);
        printf("\n  key set %zu / %zu\n", k+1, keys);

        auto model = build_model(scheme);
        if( scheme.two_key() ) two_key_probe().model_sigma = std::sqrt(model.V_2k);
#if !defined(LEGACY_BOOTSTRAP)
        ext_ks_probe(scheme.ks_raised()).model_sigma = std::sqrt(model.E_ms + model.E_ks);   // R4-1
#endif
#if defined(BLIND_ROTATION_P2)
        blind_rotation_probe().model_sigma = std::sqrt(model.blind_p2);   // R4-3: the bracket, Q domain
#endif
        last_model = model;
        const size_t trials = TRIALS/keys + (k < TRIALS%keys ? 1 : 0);
#if MSG_BITS > 1
        failure_test_lut(scheme, trials, threshold, &model, k+1==keys, keys);
#else
        failure_test(scheme, trials, threshold, &model, k+1==keys, keys);
#endif
    }
    print_failure_bitid(&last_model);
}

void failure_native_test(size_t TRIALS, double threshold) {
    printf("\n\n%s%s%s\n", BOLD_CYAN, "Experiment: Failure Probability (Native)", RESET);

    NativeScheme scheme;
    uint64_t delta_q   = (q+2) / 4;
    uint64_t delta_Q   = (Q+2) / 4;
    uint64_t delta_evk = (5*q+4) / 8;
    
    scheme.gen_sk_key();
    scheme.gen_evk_key(delta_evk);
    scheme.gen_gadget_matrix(native_bq, native_bQ, 0, 0);
    scheme.gen_bs_key(delta_Q);
    scheme.gen_ks_key();

    print_seed_warning();
    printf("  Base scheme: n=%lu, q=%lu\n", n, q);
    printf("  Accumulator scheme: N=%lu, Q=%lu\n", N, Q);
    failure_test(scheme, TRIALS, threshold);
    print_failure_bitid(nullptr);
}


#ifdef ENABLE_MEMORY_CHECK
//---------------------------
//   Memory Footprint
//---------------------------

size_t poly_bytes(const Poly& p) {
    size_t total = sizeof(Poly);
    total += p.size()*sizeof(uint64_t);
    return total;
}

size_t poly_vec_bytes(const std::vector<Poly>& v) {
    size_t total = sizeof(v);
    total += v.capacity()*sizeof(Poly);
    for( const auto& p : v ) {
        total += p.size()*sizeof(uint64_t);
    }
    return total;
}

size_t poly_2d_vec_bytes(const std::vector<std::vector<Poly>>& vv) {
    size_t total = sizeof(vv);
    total += vv.capacity()*sizeof(std::vector<Poly>);
    for( const auto& v : vv ) {
        total += poly_vec_bytes(v)-sizeof(v);
    }
    return total;
}

size_t poly_3d_vec_bytes(const std::vector<std::vector<std::vector<Poly>>>& vvv) {
    size_t total = sizeof(vvv);
    total += vvv.capacity()*sizeof(std::vector<std::vector<Poly>>);
    for (const auto& vv : vvv) {
        total += poly_2d_vec_bytes(vv)-sizeof(vv);
    }
    return total;
}

void measure_amortized(AmortizedScheme& scheme) {
    printf("\n=== Amortized Scheme: in-memory sizes ===\n");

    Poly pt(n, q);
    auto ct = scheme.encrypt(pt, (q + 2) / 4);
    size_t ct_bytes = poly_bytes(ct);
    printf("  Single Ctxt    : %10zu bytes = %8.2f KB\n",
           ct_bytes, ct_bytes / 1024.0);

    // bsk_pos: vector<vector<vector<Poly>>>
    size_t bsk_pos_bytes = poly_3d_vec_bytes(scheme.get_bsk_pos());
    printf("  bsk_pos        : %10zu bytes = %8.2f MB\n",
           bsk_pos_bytes, bsk_pos_bytes / 1024.0 / 1024.0);

    // bsk_sgn: vector<vector<Poly>>
    size_t bsk_sgn_bytes = poly_2d_vec_bytes(scheme.get_bsk_sgn());
    printf("  bsk_sgn        : %10zu bytes = %8.2f MB\n",
           bsk_sgn_bytes, bsk_sgn_bytes / 1024.0 / 1024.0);

    // ksk_aut: vector<Poly>
    size_t ksk_aut_bytes = poly_vec_bytes(scheme.get_ksk_aut());
    printf("  ksk_aut        : %10zu bytes = %8.2f MB\n",
           ksk_aut_bytes, ksk_aut_bytes / 1024.0 / 1024.0);

    // ksk: 32-bit words (P3-B)
    size_t ksk_bytes = scheme.ksk_bytes() + sizeof(std::vector<uint32_t>);
    printf("  KSK            : %10zu bytes = %8.2f MB\n",
           ksk_bytes, ksk_bytes / 1024.0 / 1024.0);

    size_t p2_bytes = 0, panel_bytes = 0;
    if( scheme.has_p2_keys() ) {
        for( const auto& coeff : scheme.get_p2_layers() ) {
            for( const auto& layer : coeff ) {
                // R4-3: the K slots a layer uses (one-hot and merged; the arrays hold 8 since K = 8 layers exist), so a
                // K = 4 layer counts the vectors it counted before the arrays were widened
                for( size_t v=0; v<layer.K && v<layer.onehot.size(); v++ ) p2_bytes += poly_vec_bytes(layer.onehot[v]);
                for( size_t v=0; v<layer.K && v<layer.merged.size(); v++ ) p2_bytes += poly_vec_bytes(layer.merged[v]);
                panel_bytes += layer.panel_bytes();   // R4-2b: the u32 panels of the blocks
            }
        }
        p2_bytes += poly_2d_vec_bytes(scheme.get_p2_last());
    }
    if( p2_bytes && !panel_bytes ) {
        printf("  bsk (P2)       : %10zu bytes = %8.2f MB\n", p2_bytes, p2_bytes / 1024.0 / 1024.0);
    } else if( panel_bytes ) {
        // R4-2b: the layout actually stored: u32 panels, and the Poly keys left (released ones: only their empty vectors;
        // the odd layer's keys always)
        printf("  bsk (P2)       : %10zu bytes = %8.2f MB (u32 panels %.2f MB, %s; Poly keys and vectors %.2f MB)\n", p2_bytes + panel_bytes,
               (p2_bytes + panel_bytes) / 1024.0 / 1024.0, panel_bytes / 1024.0 / 1024.0, kern::name(scheme.kernel_plan().resolved),
               p2_bytes / 1024.0 / 1024.0);
        p2_bytes += panel_bytes;
    }

    size_t two_key_bytes = scheme.two_key_ksk_bytes();
    if( two_key_bytes ) {
        printf("  two-key KSK    : %10zu bytes = %8.2f MB\n", two_key_bytes, two_key_bytes / 1024.0 / 1024.0);
    }

    size_t bsk_total = bsk_pos_bytes + bsk_sgn_bytes + p2_bytes;
    size_t total = bsk_total + ksk_aut_bytes + ksk_bytes + two_key_bytes;
    printf("  BSK total      : %10zu bytes = %8.2f MB\n",
           bsk_total, bsk_total / 1024.0 / 1024.0);
    printf("  All keys       : %10zu bytes = %8.2f MB\n",
           total, total / 1024.0 / 1024.0);

    // R4-5: the bootstrap context (not keys): per-thread workspaces, the accumulator arrays with the
    // finalize rows and key-switch partial sums, and the seam rows of the split pieces
    BootContext& ctx = scheme.context();
    scheme.prepare_context(ctx);
    const size_t ws_b = ctx.workspace_bytes(), arr_b = ctx.array_bytes(), seam_b = ctx.seam_bytes();
    printf("  Context (%d thread%s, schedule %s):\n", ctx.team(), ctx.team()==1 ? "" : "s", par::sched_name(ctx.sched));
    printf("    workspaces   : %10zu bytes = %8.2f MB (%zu x %.3f MB)\n", ws_b, ws_b / 1024.0 / 1024.0, ctx.ws.size(),
           ctx.ws.empty() ? 0.0 : static_cast<double>(ws_b)/static_cast<double>(ctx.ws.size()) / 1024.0 / 1024.0);
    printf("    arrays       : %10zu bytes = %8.2f MB (accumulators, finalize rows, key-switch partial sums)\n", arr_b, arr_b / 1024.0 / 1024.0);
    printf("    seams        : %10zu bytes = %8.2f MB\n", seam_b, seam_b / 1024.0 / 1024.0);
    printf("    total        : %10zu bytes = %8.2f MB\n", ws_b+arr_b+seam_b, (ws_b+arr_b+seam_b) / 1024.0 / 1024.0);
}

void run_size_amortized_measurement() {
    printf("\n%s%s%s\n", BOLD_CYAN, "Experiment: Memory Footprint", RESET);
    printf("  Base scheme: n=%lu, q=%lu\n", n, q);
    printf("  Accumulator: N=%lu, Q=%lu\n", N, Q);

    {
        AmortizedScheme scheme;
        keygen_amortized(scheme);
        measure_amortized(scheme);
    }
}
#endif


int run_experiment() {
#if defined(RUN_TESTS)
    return tests::run_all();
#elif defined(REJECT_SAMPLING)
    amortized_key_distribution();
#elif defined(FAILURE_PROBABILITY)

  #if defined(CONFIG_AMORTIZED_1024) || defined(CONFIG_AMORTIZED_2048) || defined(CONFIG_AMORTIZED_4096) || defined(CONFIG_AMORTIZED_8192) 
    // NAND: q/16 per output (paper); LUT (P3-C): half a box, q/(4p)
    failure_amortized_test(FAIL_TRIALS, MSG_BITS > 1 ? static_cast<double>(q)/(4.0*MSG_P) : static_cast<double>(q)/16.0);
  #else
    failure_native_test(FAIL_TRIALS, static_cast<double>(q)/16.0);
  #endif

#elif defined(CONFIG_AMORTIZED_1024) || defined(CONFIG_AMORTIZED_2048) || defined(CONFIG_AMORTIZED_4096) || defined(CONFIG_AMORTIZED_8192) 
    benchmark_amortized_bootstrapping();

  #ifdef ENABLE_MEMORY_CHECK
    run_size_amortized_measurement();
  #endif

#elif defined(CONFIG_NATIVE_1024) || defined(CONFIG_NATIVE_2048) || defined(CONFIG_NATIVE_4096) || defined(CONFIG_NATIVE_8192)
    benchmark_native_bootstrapping();
#else
    benchmark_amortized_bootstrapping();
#endif
    print_bitid_lines();
    return 0;
}

int main() {
    try {
        return run_experiment();
    } catch( const std::exception& e ) {
        // e.g. TWO_KEY on a set without room for the switch noise, or an h too small for R_pos;
        // flush stdout first so that a combined log keeps the order of events
        fflush(stdout);
        fprintf(stderr, "%serror: %s%s\n", RED, e.what(), RESET);
        return 1;
    }
}

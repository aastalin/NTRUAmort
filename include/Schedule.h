#ifndef SCHEDULE_H_
#define SCHEDULE_H_

//---------------------------------------------------------------------------
//   R4-3 (Stack A): P2 schedules (design_stacka 3.1, plan 3.2)
//
//   A key coefficient's l_pos + 1 bits, the sign s and the gap bits v_0..v_{l_pos-1}, are split into
//   layers, first to last:
//     first layer   k = 2 bits: s and v_0 (k_0 = 2 is fixed: critique_feasibility 9 item 5), digit s + 2 v_0,
//                   K = 4 one-hot keys, every row a source (shift 1)
//     middle layer  k = 2 or 3 bits v_b..v_{b+k-1}, b = 1 + sum_{1<=i<m} k_i, K = 2^k one-hot keys, at the
//                   shift w = 2^b (source i of a residue class r is row r + i w); n / w >= K holds whenever
//                   2^l_pos <= n, which the scheme's constructor enforces
//     tail          optional, last: k = 1 bit v_{l_pos-1}, the 1-bit CMux (K = 1) at w = 2^(l_pos-1)
//   Each layer has its own gadget: E<L> (exact, balanced_widths(Q, L)), A<L> (the same with its lowest
//   digit dropped: APPROX_ACC, L - 1 rows) or, untagged, the P2 default gadget: gadget_Q, or with
//   ACC_DROP_BITS = W its APPROX_ACC form (W must be gadget_Q's lowest width; the kept digits are its other
//   widths: nothing is re-balanced).
//   Grammar (CMakeLists.txt checks the same): schedule = layer {"," layer}, layer = k ["/" ("A"|"E") L],
//   k in {1, 2, 3}, L in 2..15 (A needs L >= 2), the first k = 2, a 1-bit layer only last, sum k = l_pos + 1.
//   Schedule::today() is today's layout 2,2,...[,1] with gadget_Q: its counts are today's.
//---------------------------------------------------------------------------

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>
#include "helper.h"

namespace p2 {

struct LayerShape {
    uint32_t k = 2;            // bits of the layer: 2 or 3 (one-hot), 1 (the CMux tail)
    uint32_t K = 4;            // one-hot keys 2^k (1 for the tail)
    uint32_t bit_offset = 0;   // first: 0; middle m: b_m = 1 + sum_{1<=i<m} k_i (gap bits b_m..b_m+k-1); tail: l_pos-1
    uint32_t gadget = 0;       // index into Schedule::gadgets
    bool first = false, tail = false;
    size_t shift() const { return first ? 1 : size_t(1) << bit_offset; }   // w: source i of a class is row r + i w
};

struct Schedule {
    std::vector<LayerShape> layers;          // execution order: first, middle layers as given, optional tail last
    std::vector<helper::Gadget> gadgets;     // distinct gadgets; index 0 = the P2 default gadget (gadget_Q, or its
                                             // approximate form under ACC_DROP_BITS)
    std::vector<std::string> tags;           // per layer: "E5", "A4" or "" (untagged)
    std::string text;                        // the spec ("2/A5,3/A4,3/A5"); "" for today's layout (ACC_DROP_BITS
                                             // alone: today's layout spelled out, "2,2,2,2")
    bool is_default = true;                  // today's layout with gadget_Q (P2_SCHEDULE and ACC_DROP_BITS unset)
    uint32_t max_K = 4; size_t max_rows = 0, max_fwd = 0;   // over all layers (workspace sizing)

    bool has_tail() const { return !layers.empty() && layers.back().tail; }
    bool any_approx() const {
        for( const auto& s : layers ) if( gadgets.at(s.gadget).kind==helper::Gadget::APPROX_ACC ) return true;
        return false;
    }
    bool any_k3() const {
        for( const auto& s : layers ) if( s.k==3 ) return true;
        return false;
    }
    size_t onehot_layers() const {           // layers with k >= 2 (p2_layers2())
        size_t c = 0;
        for( const auto& s : layers ) c += s.k>=2 ? 1 : 0;
        return c;
    }
    // EncV of layer m per key coefficient: K one-hot keys plus a merged key for every digit that can wrap (first
    // layer: v >= 2, K - 2; middle layers: v >= 1, K - 1); with K_0 derived one one-hot key fewer, which applies only
    // where a P2_DERIVE_K0 build derives K_0: K = 4 layers with an exact gadget (first 5, middle 6); the tail: 1
    size_t encv(size_t m, bool k0_derived) const {
        const LayerShape& s = layers.at(m);
        if( s.tail ) return 1;
        const bool derived = k0_derived && s.K==4 && gadgets.at(s.gadget).kind==helper::Gadget::EXACT;
        return (s.K - (derived ? 1 : 0)) + (s.first ? s.K-2 : s.K-1);
    }
    size_t encv_per_coeff(bool k0_derived) const {
        size_t c = 0;
        for( size_t m=0; m<layers.size(); m++ ) c += encv(m, k0_derived);
        return c;
    }
    // rows per key coefficient: sum_m encv(m) * rows of layer m's gadget (the BSK is h * this * N words)
    size_t rows_per_coeff(bool k0_derived) const {
        size_t c = 0;
        for( size_t m=0; m<layers.size(); m++ ) c += encv(m, k0_derived)*gadgets.at(layers[m].gadget).rows();
        return c;
    }

    static Schedule today(size_t l_pos, const helper::Gadget& gQ);
    static Schedule parse(const std::string& spec, uint64_t Q, size_t l_pos, const helper::Gadget& def, uint32_t drop_bits);

    // max_K, max_rows and max_fwd from the layers
    void finish() {
        max_K = 0; max_rows = 0; max_fwd = 0;
        for( const auto& s : layers ) {
            const helper::Gadget& g = gadgets.at(s.gadget);
            max_K = std::max(max_K, s.K);
            max_rows = std::max(max_rows, g.rows());
            max_fwd = std::max(max_fwd, g.fwd());
        }
    }
};

// the digit of a key coefficient (gap, sign bit) in layer s: first: sign + 2 (gap & 1); middle: (gap >> b) & (K-1);
// tail: (gap >> (l_pos-1)) & 1
inline size_t digit(const LayerShape& s, size_t l_pos, size_t gap, size_t sign_bit) {
    if( s.first ) return sign_bit + 2*(gap & 1);
    if( s.tail ) return (gap >> (l_pos-1)) & 1;
    return (gap >> s.bit_offset) & (s.K-1);
}

namespace detail {

// the layer shapes of the bit counts ks (first, middle layers, a 1-bit tail last), bit offsets as LayerShape says
inline std::vector<LayerShape> shapes(const std::vector<uint32_t>& ks, size_t l_pos) {
    std::vector<LayerShape> out;
    uint32_t b = 1;   // the first middle layer starts at gap bit 1 (the first layer holds the sign and gap bit 0)
    for( size_t m=0; m<ks.size(); m++ ) {
        LayerShape s;
        s.k = ks[m];
        s.K = ks[m]==1 ? 1 : uint32_t(1) << ks[m];
        s.first = (m==0);
        s.tail = (ks[m]==1);
        s.bit_offset = s.first ? 0 : s.tail ? static_cast<uint32_t>(l_pos-1) : b;
        if( !s.first ) b += ks[m];
        out.push_back(s);
    }
    return out;
}

// every field of two gadgets equal (the same gadget of one modulus)
inline bool same_gadget(const helper::Gadget& a, const helper::Gadget& b) {
    return a.mat==b.mat && a.base==b.base && a.L==b.L && a.logb==b.logb && a.mask==b.mask && a.thres==b.thres
        && a.offmod==b.offmod && a.drop==b.drop && a.width==b.width && a.shift==b.shift && a.kind==b.kind;
}

}  // namespace detail

// today's layout: the first layer, middle layers m = 1..a-1 (k = 2, b = 2m - 1; a = (l_pos + 1) / 2) and a tail iff
// l_pos + 1 is odd (b = l_pos - 1); one gadget, gQ. Its EncV and rows equal today's p2_encv_per_coeff() and l_Q rows.
inline Schedule Schedule::today(size_t l_pos, const helper::Gadget& gQ) {
    Schedule s;
    std::vector<uint32_t> ks((l_pos+1)/2, 2);
    if( (l_pos+1)%2 ) ks.push_back(1);
    s.layers = detail::shapes(ks, l_pos);
    s.gadgets = { gQ };
    s.tags.assign(s.layers.size(), "");
    s.text = "";
    s.is_default = true;
    s.finish();
    return s;
}

// The schedule of the spec `spec` (P2_SCHEDULE) for l_pos at modulus Q, whose untagged layers take the default gadget:
// def (gadget_Q), or with drop_bits = W (ACC_DROP_BITS) def without its lowest digit (W must be that digit's width,
// def at least 2 digits). An empty spec is today's layout (with drop_bits = 0: today(l_pos, def)). Throws for every
// rule of the grammar above, naming the offending layer (0-based, as the report numbers them) and the rule.
inline Schedule Schedule::parse(const std::string& spec, uint64_t Q, size_t l_pos, const helper::Gadget& def, uint32_t drop_bits)
{
    if( spec.empty() && drop_bits==0 ) return today(l_pos, def);
    const std::string at = "P2_SCHEDULE='" + spec + "'" + (drop_bits ? ", ACC_DROP_BITS=" + std::to_string(drop_bits) : "") + ": ";

    // the default gadget of the untagged layers
    helper::Gadget dg = def;
    if( drop_bits ) {
        if( def.kind!=helper::Gadget::EXACT || def.drop ) {
            throw std::runtime_error(at + "the default gadget must be exact (got " + helper::gadget_name(def) + ")");
        }
        if( def.L<2 || def.width.size()!=def.L ) {
            throw std::runtime_error(at + "the default gadget " + helper::gadget_str(def) + " has one digit: dropping it would "
                                     "keep none (ACC_DROP_BITS needs a default gadget of at least 2 digits)");
        }
        if( drop_bits!=def.width[0] ) {
            throw std::runtime_error(at + "the default gadget's lowest digit is " + std::to_string(def.width[0]) + " bits (gadget "
                                     + helper::gadget_str(def) + "; ACC_DROP_BITS drops exactly that digit and re-balances "
                                     "nothing: give ACC_DROP_BITS=" + std::to_string(def.width[0]) + ")");
        }
        dg = helper::init_gadget_widths(std::vector<uint32_t>(def.width.begin()+1, def.width.end()), Q, drop_bits);
    }

    Schedule s;
    s.gadgets = { dg };
    s.is_default = false;
    std::vector<uint32_t> ks;
    if( spec.empty() ) {   // ACC_DROP_BITS alone: today's layout, every layer untagged
        ks.assign((l_pos+1)/2, 2);
        if( (l_pos+1)%2 ) ks.push_back(1);
        s.tags.assign(ks.size(), "");
        for( size_t m=0; m<ks.size(); m++ ) s.text += (m ? "," : "") + std::to_string(ks[m]);
        s.layers = detail::shapes(ks, l_pos);
        s.finish();
        return s;
    }

    // the layers: k[/(A|E)L], comma-separated (no spaces, no empty layer)
    std::vector<std::string> tokens;
    for( size_t pos=0; ; ) {
        const size_t end = spec.find(',', pos);
        tokens.push_back(spec.substr(pos, end==std::string::npos ? std::string::npos : end-pos));
        if( end==std::string::npos ) break;
        pos = end+1;
    }
    std::vector<uint32_t> gi(tokens.size(), 0);
    s.tags.assign(tokens.size(), "");
    const std::string form = " (a layer is k or k/AL or k/EL with k in 1..3 and L in 2..15, e.g. 3/A4)";
    for( size_t m=0; m<tokens.size(); m++ ) {
        const std::string& t = tokens[m];
        const std::string lm = at + "layer " + std::to_string(m) + ": ";
        // syntax: one digit k, then nothing or "/" (A|E) L with L of one or two digits and no leading zero
        const bool tagged = t.size()>1;
        if( t.empty() || t[0]<'0' || t[0]>'9'
            || (tagged && (t.size()<4 || t.size()>5 || t[1]!='/' || (t[2]!='A' && t[2]!='E') || t[3]<'1' || t[3]>'9'
                           || (t.size()==5 && (t[4]<'0' || t[4]>'9')))) ) {
            throw std::runtime_error(lm + "'" + t + "' is not a layer" + form);
        }
        const uint32_t k = static_cast<uint32_t>(t[0]-'0');
        if( k<1 || k>3 ) {
            throw std::runtime_error(lm + "'" + t + "': k must be 1, 2 or 3 (a layer of " + std::to_string(k) + " bits is not "
                                     "supported; K = 16 and up are not written: k_0 = 2 and k <= 3, critique_feasibility 9 item 5)");
        }
        size_t L = 0;
        if( tagged ) {
            L = static_cast<size_t>(std::stoul(t.substr(3)));
            if( t[2]=='A' && L<2 ) {
                throw std::runtime_error(lm + "A" + std::to_string(L) + ": an approximate gadget needs L >= 2 (it drops the lowest "
                                         "of L balanced digits and keeps L - 1)");
            }
            if( L<2 || L>15 ) throw std::runtime_error(lm + t.substr(2) + ": L must be in 2..15" + form);
        }
        if( m==0 && k==3 ) {
            throw std::runtime_error(lm + "a 3-bit first layer is not supported (k_0 = 2, critique_feasibility 9 item 5)");
        }
        if( m==0 && k==1 ) {
            throw std::runtime_error(lm + "a 1-bit first layer is not supported (the first layer holds the sign and gap bit 0: "
                                     "k_0 = 2)");
        }
        if( k==1 && m+1!=tokens.size() ) throw std::runtime_error(lm + "a 1-bit layer must be last (the CMux tail)");
        ks.push_back(k);
        if( !tagged ) continue;   // untagged: the default gadget (index 0)
        helper::Gadget g;
        try {
            g = helper::gadget_tag(t[2], L, Q);
        } catch( const std::exception& e ) {
            throw std::runtime_error(lm + t.substr(2) + " at Q = " + std::to_string(Q) + ": " + e.what());
        }
        s.tags[m] = t.substr(2);
        size_t idx = 0;
        while( idx<s.gadgets.size() && !detail::same_gadget(s.gadgets[idx], g) ) idx++;
        if( idx==s.gadgets.size() ) s.gadgets.push_back(g);
        gi[m] = static_cast<uint32_t>(idx);
    }
    size_t sum = 0;
    for( uint32_t k : ks ) sum += k;
    if( sum!=l_pos+1 ) {
        throw std::runtime_error(at + "the bits sum to " + std::to_string(sum) + ", l_pos + 1 = " + std::to_string(l_pos+1)
                                 + " (the sign and the l_pos gap bits of a key coefficient)");
    }
    s.layers = detail::shapes(ks, l_pos);
    for( size_t m=0; m<s.layers.size(); m++ ) s.layers[m].gadget = gi[m];
    s.text = spec;
    s.finish();
    return s;
}

}  // namespace p2

#endif

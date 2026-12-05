#ifndef PARAM_H_
#define PARAM_H_

#include <cstdint>

#if defined(CONFIG_AMORTIZED_1024)
    static uint64_t q = 796673;
    static uint64_t Q = 925697;
    static uint64_t n = 1024;
    static uint64_t N = 1024;
    static uint64_t native_bQ = 8;
    static uint64_t native_bq = 4;
    static uint64_t amortized_bQ = 1ULL<<4;
    static uint64_t amortized_bA = 1ULL<<2;
    static uint64_t amortized_bq = 1ULL<<1;
    static uint64_t amortized_dropQ = 0;
    static uint64_t amortized_dropA = 0;
    static uint64_t amortized_dropq = 5;
    static uint64_t hamming = 78;
    static size_t   l_pos = 6;

#elif defined(CONFIG_AMORTIZED_2048)
    static uint64_t q = 946177;
    static uint64_t Q = 925697;
    static uint64_t n = 2048;
    static uint64_t N = 1024;
    static uint64_t native_bQ = 8;
    static uint64_t native_bq = 4;
    static uint64_t amortized_bQ = 1ULL<<4;
    static uint64_t amortized_bA = 1ULL<<3;
    static uint64_t amortized_bq = 1ULL<<2;
    static uint64_t amortized_dropQ = 0;
    static uint64_t amortized_dropA = 0;
    static uint64_t amortized_dropq = 6;
    static uint64_t hamming = 46;
    static size_t   l_pos = 7;

#elif defined(CONFIG_AMORTIZED_4096)
    static uint64_t q = 1892353;
    static uint64_t Q = 925697;
    static uint64_t n = 4096;
    static uint64_t N = 1024;
    static uint64_t native_bQ = 4;
    static uint64_t native_bq = 4;
    static uint64_t amortized_bQ = 1ULL<<4;
    static uint64_t amortized_bA = 1ULL<<4;
    static uint64_t amortized_bq = 1ULL<<2;
    static uint64_t amortized_dropQ = 0;
    static uint64_t amortized_dropA = 0;
    static uint64_t amortized_dropq = 5;
    static uint64_t hamming = 32;
    static size_t   l_pos = 9;

#elif defined(CONFIG_AMORTIZED_8192)
    static uint64_t q = 5767169;
    static uint64_t Q = 925697;
    static uint64_t n = 8192;
    static uint64_t N = 1024;
    static uint64_t native_bQ = 2048;
    static uint64_t native_bq = 8;
    static uint64_t amortized_bQ = 1ULL<<4;
    static uint64_t amortized_bA = 1ULL<<4;
    static uint64_t amortized_bq = 1ULL<<4;
    static uint64_t amortized_dropQ = 0;
    static uint64_t amortized_dropA = 0;
    static uint64_t amortized_dropq = 7;
    static uint64_t hamming = 26;
    static size_t   l_pos = 10;

#elif defined(CONFIG_NATIVE_1024)
    static uint64_t q = 249857;
    static uint64_t Q = 1205174273;
    static uint64_t n = 1024;
    static uint64_t N = 2048;
    static uint64_t native_bQ = 2048;
    static uint64_t native_bq = 4;
    static uint64_t amortized_bQ = 2048;
    static uint64_t amortized_bA = 2048; //automorphism ksk
    static uint64_t amortized_bq = 4;
    static uint64_t hamming = 70;
    static size_t   l_pos = 6;

#elif defined(CONFIG_NATIVE_2048)
    static uint64_t q = 430081;
    static uint64_t Q = 1205174273;
    static uint64_t n = 2048;
    static uint64_t N = 2048;
    static uint64_t native_bQ = 2048;
    static uint64_t native_bq = 4;
    static uint64_t amortized_bQ = 2048;
    static uint64_t amortized_bA = 2048; //automorphism ksk
    static uint64_t amortized_bq = 4;
    static uint64_t hamming = 42;
    static size_t   l_pos = 8;

#elif defined(CONFIG_NATIVE_4096)
    static uint64_t q = 557057;
    static uint64_t Q = 1205174273;
    static uint64_t n = 4096;
    static uint64_t N = 2048;
    static uint64_t native_bQ = 2048;
    static uint64_t native_bq = 4;
    static uint64_t amortized_bQ = 2048;
    static uint64_t amortized_bA = 2048; //automorphism ksk
    static uint64_t amortized_bq = 4;
    static uint64_t hamming = 31;
    static size_t   l_pos = 9;

#elif defined(CONFIG_NATIVE_8192)
    static uint64_t q = 1376257;
    static uint64_t Q = 1205174273;
    static uint64_t n = 8192;
    static uint64_t N = 2048;
    static uint64_t native_bQ = 2048;
    static uint64_t native_bq = 8;
    static uint64_t amortized_bQ = 2048;
    static uint64_t amortized_bA = 2048; //automorphism ksk
    static uint64_t amortized_bq = 8;
    static uint64_t hamming = 25;
    static size_t   l_pos = 11;

#else // default: 1024
    static uint64_t q = 249857;
    static uint64_t Q = 925697;
    static uint64_t n = 1024;
    static uint64_t N = 1024;
    static uint64_t native_bQ = 8;
    static uint64_t native_bq = 4;
    static uint64_t amortized_bQ = 16;
    static uint64_t amortized_bA = 16; //automorphism ksk
    static uint64_t amortized_bq = 4;
    static uint64_t hamming = 70;
    static size_t   l_pos = 6;
#endif

#endif

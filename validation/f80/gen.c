/* Reference values for crates/base/src/f80.rs from the x87 unit itself (x86-64 only).
   cc -O0 -o gen gen.c -lm && ./gen 3000 > ../../crates/base/tests/f80_fixture.tsv
   Each line: a b c d, then (double) of a+b, a-b, a*b, a/b, sqrtl(|a|), (a*b+c)/d, and the
   sum a+b+c+d accumulated in long double, all as bit patterns. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static uint64_t s = 88172645463325252ULL;
static uint64_t rnd(void) { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s; }
static double any(int k) {
  uint64_t r = rnd(); double x;
  switch (k % 6) {
    case 0: { uint64_t b = (r & 0x800FFFFFFFFFFFFFULL) | ((uint64_t)(1023 - 40 + rnd() % 80) << 52); memcpy(&x, &b, 8); return x; }
    case 1: { uint64_t b = (r & 0x800FFFFFFFFFFFFFULL) | ((uint64_t)(rnd() % 2047) << 52); memcpy(&x, &b, 8); return x; }
    case 2: return (double)(int64_t)(r % 2001) - 1000.0;
    case 3: { uint64_t b = (r & 0x800FFFFFFFFFFFFFULL) | ((uint64_t)(1023 + (int)(rnd() % 3) - 1) << 52); b &= ~(rnd() % 4 ? 0ULL : 0xFFFFFFFFULL); memcpy(&x, &b, 8); return x; }
    case 4: { uint64_t b = r & 0x800FFFFFFFFFFFFFULL; b >>= 0; b &= 0x8000000FFFFFFFFFULL | (rnd() << 36); memcpy(&x, &b, 8); return x; } /* subnormal */
    default: return ldexp((double)(r >> 11), -53 - (int)(rnd() % 30));
  }
}
static uint64_t bits(double x) { uint64_t b; memcpy(&b, &x, 8); return b; }
int main(int argc, char **argv) {
  int n = argc > 1 ? atoi(argv[1]) : 1000;
  for (int i = 0; i < n; i++) {
    volatile double a = any(i), b = (i % 7 == 3) ? -a * (1 + ldexp(1.0, -(int)(rnd() % 60))) : any(i / 6), c = any(i / 36 + i), d = any(i + 1);
    volatile long double A = a, B = b, C = c, D = d, t;
    printf("%016llx\t%016llx\t%016llx\t%016llx", (unsigned long long)bits(a), (unsigned long long)bits(b), (unsigned long long)bits(c), (unsigned long long)bits(d));
    double r[7];
    t = A + B; r[0] = (double)t; t = A - B; r[1] = (double)t; t = A * B; r[2] = (double)t; t = A / B; r[3] = (double)t;
    t = sqrtl(fabsl(A)); r[4] = (double)t; t = A * B; t = t + C; t = t / D; r[5] = (double)t;
    t = 0; t += A; t += B; t += C; t += D; r[6] = (double)t;
    for (int j = 0; j < 7; j++) printf("\t%016llx", (unsigned long long)bits(r[j]));
    printf("\n");
  }
  return 0;
}

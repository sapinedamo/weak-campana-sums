#include <iostream>
#include <vector>
#include <cassert>
#include <cstdint>
#include <numeric>
#include <random>
using wide=__uint128_t;
#define __host__
#define __device__
#define __global__
unsigned __umulhi(unsigned x,unsigned y){return (uint64_t(x)*y)>>32;}
unsigned long long __umul64hi(unsigned long long x,unsigned long long y){return (wide(x)*y)>>64;}
template<class T>T atomicAdd(T* ptr,T in){auto old=*ptr;*ptr+=in;return old;}
struct Dim {unsigned x;};
Dim blockDim{256},blockIdx{},threadIdx{};

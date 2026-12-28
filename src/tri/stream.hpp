#pragma once
#include "core.hpp"
// Counter-based SplitMix64 stream: unique counter range per particle.
struct Stream {
  static constexpr unsigned idBits=36, drawBits=28;
  static_assert(idBits+drawBits == numeric_limits<U>::digits);
  static constexpr U idLimit=U(1)<<idBits, span=U(1)<<drawBits;
  const U key, base;
  U used = 0;
  Stream(U seed, U id) : key(seed), base(encode(id)) {}
  static U encode(U id) {
    need(id < idLimit, "particle ID overflow");
    return id << drawBits;
  }
  U operator()() {
    if (used >= span) throw overflow_error("random stream exhausted");
    U z = key + salt * (base | used++);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }
};

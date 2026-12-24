#pragma once
#include "space.hpp"
struct Result { u64 count = 0, sum = 0, xr = 0, recheck = 0, tested = 0; bool truncated = false; std::vector<u64> ids; char note[96] = ""; };
enum Mode { COUNT = 0, HASH = 1, IDS = 2 };
// method: 0 enumerate (i), 1 nested-loop with bounds and vector leaf (vi), 2 same with loop intervals on the last two fractions (grid), 3 automatic choice of 1 or 2
Result run_query(Space& sp, const Table& t, const std::vector<Con>& q, int method, int mode, int threads);
static inline u64 mix64(u64 x) { x += 0x9e3779b97f4a7c15ull; x = (x ^ x >> 30) * 0xbf58476d1ce4e5b9ull; x = (x ^ x >> 27) * 0x94d049bb133111ebull; return x ^ x >> 31; }

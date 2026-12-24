// Candidate spaces with exact counts, rank and unrank.
#pragma once
#include "canon.hpp"
#include <bitset>
#include <memory>
#include <string>
#include <array>
typedef uint64_t u64;
u64 binom(int n, int k);
struct Space {
  virtual ~Space() {}
  virtual u64 count() = 0; virtual void unrank(u64 id, Cand& c) = 0; virtual u64 rank(const Cand& c) = 0; // rank: slots in any order for grids, slot order for templates
  virtual bool grid() const = 0; std::vector<int> univ;
};
// (a) all m-subsets of a list, amounts w_i >= 1 with sum W (W = 100 / step percent)
struct Grid : Space {
  std::vector<int> el; int pos[NZ]; int m, W; u64 np; std::vector<uint8_t> pat[MAXM];
  Grid(std::vector<int> e, int m, int W);
  bool grid() const override { return true; }
  u64 count() override { return binom(el.size(), m) * np; }
  void unrank(u64 id, Cand& c) override; u64 rank(const Cand& c) override;
  static u64 comb_rank(int n, int k, const int* idx); static void comb_unrank(int n, int k, u64 r, int* idx);
};
// (b) template: slots with element lists, a list of amount vectors, order constraints inside equivalent sites, distinct elements,
// and charge neutrality: some choice of one oxidation state per element makes the sum of amount*state zero
typedef std::bitset<1280> Chg; constexpr int CH0 = 640, NCH = 1280;
struct Templ : Space {
  int s; std::vector<std::vector<int>> list; std::vector<int> prev; std::vector<std::array<int,MAXM>> pats; bool neutral;
  std::vector<int> ox[NZ]; std::vector<std::vector<int>> cls; std::vector<int> ncls; std::vector<std::vector<std::vector<int>>> clsox; // per slot: class of element, states of class
  std::vector<u64> patcum, rad; std::vector<std::vector<uint32_t>> cum; int same[MAXM][64][MAXM];
  Templ(std::vector<std::vector<int>> l, std::vector<int> prev, std::vector<std::array<int,MAXM>> p, bool neu, const std::vector<int>* oxs);
  bool grid() const override { return false; }
  Chg extend(const Chg& c, int slot, int cl, int amt) const;
  u64 clsmask(const Chg& c, int amt) const;          // elements of the last slot that can close the charge
  void penmasks(const Chg& c, const int* amt, u64* out) const; // for each class of slot s-2
  u64 distinct_mask(const int* ix) const;            // last-slot mask from order and distinctness
  bool okprefix(const int* ix, int lev) const;
  void build(); u64 count() override; void unrank(u64 id, Cand& c) override; u64 rank(const Cand& c) override;
  u64 raw(const int* ix) const { u64 r = 0; for (int i = 0; i + 2 < s; i++) r = r * list[i].size() + ix[i]; return r; }
};

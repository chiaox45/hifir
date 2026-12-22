# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Factor-only observer on the unpinned replay and Schur capture overlays."""

import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Replay requires enabled assertions")

sys.path.insert(0, str(Path("research/schur").resolve()))
from capture import capture, insert

out = Path(sys.argv[1])
capture(out)
f = out / "research/replay/stock.cpp"
s = f.read_text()
s = insert(
    s,
    "  audit.solve(n);",
    """  order_probe::Audit().record(G);
  return 0;  // Factorization only. No preconditioner applications or solves.""",
)
s = insert(
    s,
    "      auto i = e.candidate.row",
    r"""      std::printf("growth %zu %zu %.17g %.17g %.17g\n",e.attempt,e.position,
                  e.lower.estimate,e.upper.estimate,e.limit);""",
)
f.write_text(s)
f = out / "src/hif/alg/factor.hpp"
s = f.read_text()
s = insert(
    s,
    "  Crout step;",
    r"""
  // One record per original sparse slot. Only a provisional candidate
  // survives until the two successive stock filters have been observed.
  const auto prefix = "trace"+std::to_string(cur_level);
  std::ofstream raw(prefix+"slots", std::ios::binary);
  raw.exceptions(std::ios::badbit | std::ios::failbit);
  struct Entry { int pivot, dest, side, stage; double value; };
  static_assert(sizeof(Entry)==24);
  std::vector<Entry> entries;
  std::vector<size_t> slot(n*2);
  auto mark = [&](const auto& v, int upper, int stage, int j) {
    const auto& map = upper ? Q : P;
    for(size_t k=0;k<v.size();++k){
      const auto i=v.idx(k);
      if(stage==0){
        if(i>=2*n || map[i]<0 || size_t(map[i])>=n) throw std::runtime_error("slot");
        slot[i]=entries.size();
        entries.push_back({j,int(map[i]),upper,0,double(v.val(k))});
      } else {
        auto& z=entries.at(slot[i]);
        if(z.stage!=stage-1 || z.dest!=map[i] || z.value!=v.val(k))
          throw std::runtime_error("changed value");
        z.stage=stage;
      }
    }
    if(stage==2 && entries.size()){
      raw.write(reinterpret_cast<const char*>(entries.data()),sizeof(Entry)*entries.size());
      entries.clear();
    }
  };
  std::ofstream diag(prefix+"diag",std::ios::binary);
  diag.exceptions(std::ios::badbit | std::ios::failbit);
  struct Diag {int pivot, dest; double before, after;};
  std::vector<Diag> changes;
""",
)
s = insert(
    s,
    "    step.update_diag<IsSymm>(l, ut, m2, d);",
    r"""
    changes.clear();
    for(size_t k=0;k<ut.size();++k) {
      const auto i=ut.idx(k);
      if(i<m2) changes.push_back({int(size_t(step)),int(i),double(d[i]),0.});
    }""",
)
s = insert(
    s,
    "    const size_type ori_ut_size",
    r"""
    for(auto& z: changes) z.after=d[z.dest];
    if(!changes.empty())
      diag.write(reinterpret_cast<const char*>(changes.data()),changes.size()*sizeof(Diag));""",
)
for v, side in [("ut", 1), ("l", 0)]:
    marker = "    apply_num_dropping(tau_" + ("U" if side else "L")
    pos = s.index(marker)
    at = s.index("\n", pos)
    s = s[:at] + f"\n    mark({v},{side},1,step);" + s[at:]
    s = insert(s, marker, f"    mark({v},{side},0,step);")
    s = insert(
        s,
        ("    ut.sort_indices();" if side else "    // update position\n"),
        f"    mark({v},{side},2,step);",
    )
s = insert(
    s, "  if (trace) trace->record(m, info_counter, 0);", "  raw.close(); diag.close();"
)
f.write_text(s)

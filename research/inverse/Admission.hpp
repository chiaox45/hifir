///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////

/*!
 * \file research/inverse/Admission.hpp
 * \brief Live memory admission for the single-process prefix diagnostic
 * \author HIFIR contributors

\verbatim
Copyright (C) 2021 NumGeom Group at Stony Brook University

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU Affero General Public License as published
by the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU Affero General Public License for more details.

You should have received a copy of the GNU Affero General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.
\endverbatim

 */

#ifndef _HIF_PREFIX_ADMISSION_HPP
#define _HIF_PREFIX_ADMISSION_HPP

#include <sys/resource.h>
#include <unistd.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>

#ifndef DOXYGEN_SHOULD_SKIP_THIS
namespace prefix_audit {
constexpr size_t MiB = 1u << 20, GiB = 1024 * MiB;
constexpr size_t invalid = SIZE_MAX, slack = 512 * MiB;
static_assert(sizeof(size_t) == 8 && sizeof(int) == 4 && sizeof(double) == 8 &&
                  sizeof(std::ptrdiff_t) == 8,
              "requires LP64");

inline size_t add(size_t a, size_t b) {
  return a > invalid - b ? invalid : a + b;
}
inline size_t mul(size_t a, size_t b) {
  return b && a > invalid / b ? invalid : a * b;
}

inline size_t kib(const char* file, const char* key) {
  auto f = std::fopen(file, "r");
  if (!f) return invalid;
  char   line[512];
  size_t value = invalid;
  while (std::fgets(line, sizeof line, f)) {
    if (std::strncmp(line, key, std::strlen(key))) continue;
    char   units[16];
    size_t k;
    if (std::sscanf(line + std::strlen(key), "%zu %15s", &k, units) == 2 &&
        !std::strcmp(units, "kB"))
      value = mul(k, 1024);
    break;
  }
  std::fclose(f);
  return value;
}

// Linux cgroup v2. The root has no memory.max. Require all ancestors
// below it to be readable, even if the leaf itself is unlimited.
inline size_t headroom() {
  size_t available = kib("/proc/meminfo", "MemAvailable:");
  if (available == invalid) return invalid;
  char       path[4096] = "/sys/fs/cgroup";
  const auto root       = std::strlen(path);
  auto       f          = std::fopen("/proc/self/cgroup", "r");
  if (!f) return invalid;
  bool ok =
      std::fscanf(f, "0::%4000[^\n]", path + root) == 1 && path[root] == '/';
  std::fclose(f);
  if (!ok || std::strstr(path, "/../")) return invalid;
  while (path[root] && path[root + 1]) {
    auto end = path + std::strlen(path);
    std::strcpy(end, "/memory.max");
    f = std::fopen(path, "r");
    if (!f) return invalid;
    char limit[64] = {};
    ok             = std::fgets(limit, sizeof limit, f) != nullptr;
    std::fclose(f);
    if (!ok) return invalid;
    if (std::strcmp(limit, "max\n")) {
      size_t cap, current;
      if (std::sscanf(limit, "%zu", &cap) != 1 || cap == invalid)
        return invalid;
      std::strcpy(end, "/memory.current");
      f = std::fopen(path, "r");
      if (!f) return invalid;
      ok = std::fscanf(f, "%zu", &current) == 1;
      std::fclose(f);
      if (!ok) return invalid;
      available = std::min(available, cap - std::min(current, cap));
    }
    *end                     = 0;
    *std::strrchr(path, '/') = 0;
  }
  return available;
}

inline void flush() {
  if (std::fflush(stderr) || std::ferror(stderr)) std::_Exit(74);
}

// Each entry describes count equal-sized arrays. Round independently.
// Invalid totals propagate all the way to the verdict.
struct Request {
  size_t bytes = 0;
  bool   first = true;
  void   arrays(const char* name, size_t count, size_t length, size_t width) {
    const long page    = sysconf(_SC_PAGESIZE);
    auto       raw     = mul(length, width);
    auto       padded  = page > 0 ? add(raw, page - 1) : invalid;
    auto       rounded = padded == invalid ? invalid : padded / page * page;
    bytes              = add(bytes, mul(count, rounded));
    std::fprintf(stderr, R"(%s["%s",%zu,%zu,%zu,%zu])", first ? "" : ",", name,
                   count, length, width, rounded);
    first = false;
  }
  void sparse(const char* name, size_t slots, size_t copies = 1,
              bool augmented = false) {
    arrays(name, copies, slots, 4);
    arrays(name, copies, slots, 8);
    if (augmented) {
      arrays("node", copies, slots, 4);
      arrays("links", 3 * copies, slots, 8);
    }
  }
};

struct Audit {
  size_t level = 0, attempt = 0, n = 0, z = 0, expected = 0, workspace_rows = 0;
  size_t input_capacity = 0, upper = 0, lower = 0, dense_limit = 0, stage = 0,
         old_capacity = 0, overlap = 0;
  bool pivot = false, retry = false, discarded = false, committed = false;
  // Track the two value arrays by object identity across reallocations.
  const void *u_values = nullptr, *l_values = nullptr;
  const char* fixture      = "";
  const char* deny_phase   = "";
  size_t      deny_attempt = invalid;
  bool        forced(const char* name) const {
#  ifdef HIF_PREFIX_FIXTURES
    return !std::strcmp(name, fixture);
#  else
    (void)name;
    return false;
#  endif
  }
  template <class Fill>
  void check(const char* phase, Fill fill, const char* failure = nullptr) {
    struct rlimit lim{};
    const auto    v    = kib("/proc/self/status", "VmSize:");
    const auto    peak = kib("/proc/self/status", "VmPeak:");
    const auto    rss  = kib("/proc/self/status", "VmHWM:");
    const auto    free = headroom();
    size_t        cap  = getrlimit(RLIMIT_AS, &lim) == 0
                             ? std::min<size_t>(stage, lim.rlim_cur)
                             : 0;
    std::fprintf(
        stderr,
        R"({"phase":"%s","level":%zu,"attempt":%zu,"retry":%d,"pivot":%d,"n":%zu,"z":%zu,"input_capacity":%zu,"U_capacity":%zu,"L_capacity":%zu,"old_capacity":%zu,"overlap_bytes":%zu,"dense_limit":%zu,"arrays":[)",
        phase, level, attempt, retry, pivot, n, z, input_capacity, upper, lower,
        old_capacity, overlap, dense_limit);
    Request request;
    fill(request);
    // Account conservatively for every mapped page still to be touched.
    // At launch also require the full process limit in available memory.
    const auto need = add(add(v, request.bytes), slack);
    if (!std::strcmp(phase, "entry") &&
        ((retry && forced("retry")) ||
         (level > 1 && pivot && !retry && forced("inherit"))))
      cap = std::min(cap, need);
#  ifdef HIF_PREFIX_FIXTURES
    if (attempt == deny_attempt && !std::strcmp(phase, deny_phase))
      cap = std::min(cap, need);
#  endif
    const auto  resident = level ? need : std::max(need, cap);
    const char* verdict  = failure ? failure
                           : (!cap || free == invalid || v == invalid ||
                             peak == invalid || rss == invalid)
                               ? "unreadable"
                           : need == invalid                ? "overflow"
                           : need >= cap                    ? "address"
                           : add(resident, 8 * GiB) >= free ? "pressure"
                                                            : "allow";
    std::fprintf(
        stderr,
        R"(],"vm":%zu,"peak":%zu,"peak_rss":%zu,"headroom":%zu,"cap":%zu,"increment":%zu,"slack":%zu,"verdict":"%s"})"
        "\n",
        v, peak, rss, free, cap, request.bytes, slack, verdict);
    flush();
    // No exception construction, stack unwinding, fallback or allocator call.
    if (std::strcmp(verdict, "allow")) std::_Exit(75);
  }
  void assembly(size_t d, size_t w, size_t budget, bool detail) {
    struct rlimit lim{};
    if (getrlimit(RLIMIT_AS, &lim)) std::_Exit(75);
    stage = std::min<size_t>(lim.rlim_cur,
                             (w > (d == 2 ? 224u : 50u) ? 12 : 3) * GiB);
    dense_limit =
        std::min<size_t>(budget, (w > (d == 2 ? 224u : 50u) ? 512 : 64) * MiB);
    n = expected = w * w * (d == 2 ? 1 : w);
    size_t side  = w + 2;
    z            = n * (d == 2 ? 9 : 27);
    check("assembly", [&](Request& r) {
      r.arrays("entries", 1, z, 8);
      r.arrays("xyz", 1, side * side * (d == 2 ? 1 : side), 24);
      r.arrays("ids", 1, side * side * (d == 2 ? 1 : side), 4);
      r.arrays("flips", 1, d * side, 4);
      r.arrays("masks", 2, n, 1);
      r.sparse("csr", z);
      r.arrays("offsets", 3, n + 1, 8);
      r.arrays("trace_maps", 4, n, 8);
      if (detail) r.arrays("detail", 1, 64 * MiB, 1);
    });
  }
  template <class Matrix>
  void begin(const Matrix& a, size_t l, bool use_pivot, int factor) {
    if (level) ++attempt;
    const bool invalid_path = (level && !discarded && !committed) ||
                              l != (discarded ? level : level + 1) ||
                              (pivot && !use_pivot);
    level     = l;
    pivot     = use_pivot;
    retry     = discarded;
    discarded = committed = false;
    n                     = a.nrows();
    z                     = a.nnz();
    input_capacity        = a.vals().capacity();
    upper = lower = 0;
    check(
        "entry",
        [&](Request& r) {
          r.sparse("counterpart", z);
          r.sparse("LU", mul(z, factor), 2, pivot);
          // Conversion and matching scratch are separate from the LU forecast.
          r.sparse("preprocessing", z, 2);
          r.arrays("offsets", 8, n + 1, 8);
          r.arrays("preprocess_vectors", 32, n, 8);
          scratch(r);
        },
        invalid_path || factor <= 0 || n != expected || (retry && !pivot)
            ? "configuration"
            : nullptr);
    entered("counterpart");
  }
  void scratch(Request& r) const {
    r.arrays("permutation_and_crout", 40, n, 8);
    if (pivot) r.arrays("pivot_lists", 16, n, 8);
  }
  void entered(const char* name) const {
    std::fprintf(stderr,
                 R"({"entered":"%s","attempt":%zu})"
                 "\n",
                 name, attempt);
    flush();
  }
  void reserve(const char* side, size_t factor, size_t live_upper,
               const void* values) {
    upper = live_upper;
    check(side, [&](Request& r) {
      r.sparse(side, mul(z, factor), 1, pivot);
      if (*side == 'U') {
        r.sparse("pending_L", mul(z, factor), 1, pivot);
        r.arrays("pending_offsets", 1, n + 1, 8);
      }
      scratch(r);
    });
    entered(side);
    (*side == 'U' ? u_values : l_values) = values;
  }
  void installed(const void* array, size_t capacity) {
    if (array == u_values) upper = capacity;
    if (array == l_values) lower = capacity;
  }
  void growth(const void* array, size_t old, size_t replacement, size_t width) {
    if (!old || !level) return;
    old_capacity      = old;
    overlap           = mul(add(old, replacement), width);
    const char* phase = array == u_values   ? "grow_U"
                        : array == l_values ? "grow_L"
                                            : "growth";
    // VmSize includes the entire old allocation up to the copy.
    check(
        phase,
        [&](Request& r) { r.arrays("replacement", 1, replacement, width); },
        replacement <= old || overlap == invalid ? "overflow" : nullptr);
    if (array == u_values || array == l_values) entered(phase);
    old_capacity = overlap = 0;
  }
  void split(size_t l, size_t u, size_t lc, size_t uc) {
    if (lower != lc || upper != uc) std::_Exit(76);
    lower = lc;
    upper = uc;
    check("split", [&](Request& r) {
      r.sparse("L_split", l, 2);
      r.sparse("U_split_convert", u, 3);
      r.arrays("split_offsets", 12, n + 1, 8);
    });
  }
  void schur(size_t slots, size_t rows, size_t promoted_width) {
    lower = upper = 0;
    u_values = l_values = nullptr;
    check("schur", [&](Request& r) {
      r.sparse("numeric", slots);
      if (promoted_width) r.arrays("accumulator", 1, rows, promoted_width);
    });
    entered("schur");
  }
  void maps(size_t m, size_t rows, size_t cols) {
    // Also reached on reset, when there is no Schur assembly.
    check(
        "maps",
        [&](Request& r) {
          r.arrays("survivors", 2, m <= n ? n - m : invalid, sizeof(size_t));
        },
        rows != n || cols != n || m > n ? "lineage" : nullptr);
    entered("maps");
  }
  void extraction(Request& r) const {
    // Separate bounds because each side rounds its buffers independently.
    r.sparse("E", z);
    r.sparse("F", z);
    r.arrays("offsets", 4, n + 1, 8);
  }
  static void pending_qr(Request& r, size_t s) {
    r.arrays("backup", 1, mul(s, s), 8);
    r.arrays("lapack", 1, 256 * MiB, 1);
    r.arrays("qr_vectors", 4, s, 8);
  }
  void dense(size_t s) {
    auto pair = mul(mul(s, s), 16);
    check(
        "dense",
        [&](Request& r) {
          r.arrays("dense", 1, mul(s, s), 8);
          pending_qr(r, s);
          extraction(r);
        },
        pair > dense_limit ? "dense_limit" : nullptr);
    entered("dense");
  }
  void extract(size_t s) {
    check("extract", [&](Request& r) {
      extraction(r);
      if (s) pending_qr(r, s);
    });
    entered("extract");
  }
  void backup(size_t s) {
    check("backup", [&](Request& r) { pending_qr(r, s); });
    entered("backup");
  }
  void workspace(double work) {
    check("geqp3", [&](Request& r) {
      // Keep the 256 MiB allowance through the query. The exact request
      // consumes part of the allowance rather than replacing it.
      if (!(work > 0 && work <= 32 * MiB && work == std::floor(work))) {
        r.arrays("work", 1, invalid, 8);
        return;
      }
      r.arrays("work", 1, size_t(work), 8);
      r.arrays("lapack_remaining", 1, 32 * MiB - size_t(work), 8);
    });
  }
  void solve(size_t rows) {
    check(
        "solve",
        [&](Request& r) {
          r.arrays("krylov", 40, rows, 8);
          r.arrays("recursive", 1, workspace_rows, 8);
        },
        !committed ? "missing_commit" : nullptr);
  }
  template <class Attempt>
  void counts(const Attempt& a) const {
    std::fprintf(
        stderr,
        R"({"event":"counts","level":%zu,"attempt":%zu,"n":%zu,"pre":%zu,"planned":%zu,"eligible":%zu,"accepted":%zu,"diagonal":%zu,"inverse":%zu,"swaps":%zu,"committed":null})"
        "\n",
        level, attempt, n, a.preprocessed, a.planned, a.eligible, a.accepted,
        a.diagonal, a.inverse, a.swaps);
    flush();
    if (a.planned || a.preprocessed != a.eligible || a.incoming != n)
      std::_Exit(76);
  }
  void finish(bool retrying) {
    u_values = l_values = nullptr;
    lower = upper = 0;
    discarded     = retrying;
    if (retrying) {
      std::fprintf(
          stderr,
          R"({"event":"discard","level":%zu,"attempt":%zu,"retry":true,"committed":null})"
          "\n",
          level, attempt);
      flush();
    }
  }
  template <class Perm>
  void commit(size_t m, size_t slots, const Perm& p, const Perm& q) {
    if (m > n) std::_Exit(76);
    expected       = n - m;
    committed      = true;
    workspace_rows = add(workspace_rows, n);
    std::fprintf(
        stderr,
        R"({"event":"commit","level":%zu,"attempt":%zu,"committed":%zu,"remaining":%zu,"slots":%zu)",
        level, attempt, m, expected, slots);
#  ifdef HIF_PREFIX_FIXTURES
    for (auto perm : {&p, &q}) {
      std::fprintf(stderr, ",\"%s\":[", perm == &p ? "row" : "col");
      for (size_t i = 0; i < n; ++i)
        std::fprintf(stderr, "%s%zu", i ? "," : "", size_t((*perm)[i]));
      std::fputc(']', stderr);
    }
#  else
    (void)p;
    (void)q;
#  endif
    std::fprintf(stderr, "}\n");
    flush();
  }
};
inline Audit audit;
}  // namespace prefix_audit
#  define HIF_ALLOCATION_AUDIT(call) ::prefix_audit::audit.call
#endif
#endif

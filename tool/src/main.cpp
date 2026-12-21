// SeedAlign: reduced-alphabet seed diagonal voting + Smith-Waterman.
// Original implementation. Scoring matrix: BLOSUM62 (published matrix).
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

// Amino-acid order for BLOSUM62: A R N D C Q E G H I L K M F P S T W Y V
const int kBLOSUM62[20][20] = {
    { 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0},
    {-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3},
    {-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3},
    {-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3},
    { 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
    {-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0, 0,-2,-1,-2},
    {-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2},
    { 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3},
    {-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3},
    {-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3},
    {-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1},
    {-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2},
    {-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1},
    {-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1},
    {-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2},
    { 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2},
    { 0,-1, 0,-1,-1, 0,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0},
    {-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3},
    {-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1},
    { 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4},
};

inline int aa_code(char c) {
    switch (c) {
        case 'A': return 0; case 'R': return 1; case 'N': return 2;
        case 'D': return 3; case 'C': return 4; case 'Q': return 5;
        case 'E': return 6; case 'G': return 7; case 'H': return 8;
        case 'I': return 9; case 'L': return 10; case 'K': return 11;
        case 'M': return 12; case 'F': return 13; case 'P': return 14;
        case 'S': return 15; case 'T': return 16; case 'W': return 17;
        case 'Y': return 18; case 'V': return 19;
        default: return 20; // unknown / ambiguous
    }
}

// Seeding alphabet: exact amino-acid identity (20 groups).
// -1 = skip k-mer containing an unknown residue.
inline int seed_group(int aa) {
    return (aa <= 19) ? aa : -1;
}

struct Seq {
    std::string id;
    std::vector<unsigned char> a; // aa codes, 20 = unknown
};

bool read_fasta(const char* path, std::vector<Seq>& out) {
    std::ifstream in(path);
    if (!in) return false;
    std::string line;
    Seq cur;
    bool have = false;
    auto flush = [&]() {
        if (have) out.push_back(std::move(cur));
        cur = Seq();
        have = false;
    };
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            flush();
            std::string hdr = line.substr(1);
            size_t sp = hdr.find_first_of(" \t");
            cur.id = (sp == std::string::npos) ? hdr : hdr.substr(0, sp);
            have = true;
        } else if (have) {
            cur.a.reserve(cur.a.size() + line.size());
            for (char ch : line) {
                char u = (ch >= 'a' && ch <= 'z') ? char(ch - 'a' + 'A') : ch;
                cur.a.push_back((unsigned char)aa_code(u));
            }
        }
    }
    flush();
    return true;
}

int g_match_bonus = 0;
// Smith-Waterman local alignment, affine gaps, max score only.
// gap open 11, extend 1 (BLOSUM62 convention).
int g_gap_open = 11;
int g_e_per_target = 1;
int g_gap_ext = 2;
int smith_waterman(const unsigned char* q, int m, const unsigned char* d, int n,
                   std::vector<int>& Hprev, std::vector<int>& Hcurr,
                   std::vector<int>& Fprev, std::vector<int>& Fcurr,
                   std::vector<int>& Ecurr) {
    const int NEG = -1000000000;
    const int OPEN = g_gap_open;
    const int EXT = g_gap_ext;
    std::fill(Hprev.begin(), Hprev.end(), 0);
    std::fill(Fprev.begin(), Fprev.end(), NEG);
    int best = 0;
    for (int i = 1; i <= m; ++i) {
        Hcurr[0] = 0;
        Ecurr[0] = NEG;
        Fcurr[0] = NEG;
        const unsigned char qa = q[i - 1];
        const int* hprev = Hprev.data();
        const int* fprev = Fprev.data();
        int* hcurr = Hcurr.data();
        int* fcurr = Fcurr.data();
        int* ecurr = Ecurr.data();
        for (int j = 1; j <= n; ++j) {
            int e = hcurr[j - 1] - OPEN;
            int e2 = ecurr[j - 1] - EXT;
            if (e2 > e) e = e2;
            ecurr[j] = e;
            int f = hprev[j] - OPEN;
            int f2 = fprev[j] - EXT;
            if (f2 > f) f = f2;
            fcurr[j] = f;
            int diag = hprev[j - 1] + (qa <= 19 && d[j - 1] <= 19 ? kBLOSUM62[qa][d[j - 1]] + (qa == d[j - 1] ? g_match_bonus : 0) : 0);
            int v = diag;
            if (e > v) v = e;
            if (f > v) v = f;
            if (v < 0) v = 0;
            hcurr[j] = v;
            if (v > best) best = v;
        }
        Hprev.swap(Hcurr);
        Fprev.swap(Fcurr);
    }
    return best;
}

int g_align_mode = 0;
int needleman_waterman(const unsigned char* q, int m, const unsigned char* d, int n,
                       std::vector<int>& Hprev, std::vector<int>& Hcurr,
                       std::vector<int>& Fprev, std::vector<int>& Fcurr,
                       std::vector<int>& Ecurr) {
    const int NEG = -1000000000;
    const int OPEN = g_gap_open;
    const int EXT = g_gap_ext;
    // Initialize first row/col
    for (int j = 0; j <= n; ++j) {
        Hprev[j] = (g_align_mode == 2) ? 0 : (j == 0 ? 0 : -OPEN - (j - 1) * EXT);
        Fprev[j] = NEG;
    }
    // E for first row not used
    int best = Hprev[n];
    for (int i = 1; i <= m; ++i) {
        Hcurr[0] = (g_align_mode == 2) ? 0 : -OPEN - (i - 1) * EXT;
        Ecurr[0] = NEG;
        Fcurr[0] = NEG;
        const unsigned char qa = q[i - 1];
        const int* hprev = Hprev.data();
        const int* fprev = Fprev.data();
        int* hcurr = Hcurr.data();
        int* fcurr = Fcurr.data();
        int* ecurr = Ecurr.data();
        for (int j = 1; j <= n; ++j) {
            int e = hcurr[j - 1] - OPEN;
            int e2 = ecurr[j - 1] - EXT;
            if (e2 > e) e = e2;
            ecurr[j] = e;
            int f = hprev[j] - OPEN;
            int f2 = fprev[j] - EXT;
            if (f2 > f) f = f2;
            fcurr[j] = f;
            int diag = hprev[j - 1] + (qa <= 19 && d[j - 1] <= 19 ? kBLOSUM62[qa][d[j - 1]] + (qa == d[j - 1] ? g_match_bonus : 0) : 0);
            int v = diag;
            if (e > v) v = e;
            if (f > v) v = f;
            hcurr[j] = v;
            if (v > best) best = v;
        }
        Hprev.swap(Hcurr);
        Fprev.swap(Fcurr);
    }
    if (g_align_mode == 1) return Hprev[n];
    // semi-global: best over last row (free end gaps in target) and last col (free end gaps in query)
    // Hprev is last row after loop; need also consider last column values - we tracked best over all cells,
    // which for semi-global with free end gaps is equivalent to max over last row/col.
    return best;
}

struct AlignFeatures { int raw; int align_len; int q_aligned; int t_aligned; int identities; int gaps; };
AlignFeatures smith_waterman_traceback(const unsigned char* q, int m, const unsigned char* d, int n) {
    const int NEG = -1000000000;
    const int OPEN = g_gap_open;
    const int EXT = g_gap_ext;
    std::vector<std::vector<int>> H(m+1, std::vector<int>(n+1, 0));
    std::vector<std::vector<int>> E(m+1, std::vector<int>(n+1, NEG));
    std::vector<std::vector<int>> F(m+1, std::vector<int>(n+1, NEG));
    int best = 0, bi = 0, bj = 0;
    for (int i = 1; i <= m; ++i) {
        for (int j = 1; j <= n; ++j) {
            int e = std::max(H[i][j-1] - OPEN, E[i][j-1] - EXT);
            E[i][j] = e;
            int f = std::max(H[i-1][j] - OPEN, F[i-1][j] - EXT);
            F[i][j] = f;
            int diag = H[i-1][j-1] + (q[i-1] <= 19 && d[j-1] <= 19 ? kBLOSUM62[q[i-1]][d[j-1]] + (q[i-1]==d[j-1]?g_match_bonus:0) : 0);
            int v = std::max({0, diag, e, f});
            H[i][j] = v;
            if (v > best) { best = v; bi = i; bj = j; }
        }
    }
    AlignFeatures feat{best, 0, 0, 0, 0, 0};
    if (best <= 0) return feat;
    int i = bi, j = bj;
    // Traceback: state 0=H, 1=E (gap in query, consume target), 2=F (gap in target, consume query)
    int state = 0;
    while (i > 0 && j > 0) {
        if (state == 0) {
            int diag = H[i-1][j-1] + (q[i-1] <= 19 && d[j-1] <= 19 ? kBLOSUM62[q[i-1]][d[j-1]] + (q[i-1]==d[j-1]?g_match_bonus:0) : 0);
            if (H[i][j] == diag && diag > 0) {
                feat.align_len++; feat.q_aligned++; feat.t_aligned++;
                if (q[i-1] == d[j-1]) feat.identities++;
                i--; j--;
            } else if (H[i][j] == E[i][j]) {
                state = 1;
            } else if (H[i][j] == F[i][j]) {
                state = 2;
            } else break;
        } else if (state == 1) {
            feat.align_len++; feat.t_aligned++; feat.gaps++;
            if (E[i][j] == H[i][j-1] - OPEN) { j--; state = 0; }
            else { j--; } // extend
        } else if (state == 2) {
            feat.align_len++; feat.q_aligned++; feat.gaps++;
            if (F[i][j] == H[i-1][j] - OPEN) { i--; state = 0; }
            else { i--; }
        }
    }
    return feat;
}

struct Hit {
    int target_idx;
    double bits;
    double evalue;
    double seed_bits = 0;
};

struct Params {
    int k = 3;
    int ungapped_thresh = 20;
    int ungapped_ext = 50;
    int max_hits = 4000;
};

} // namespace

int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "usage: seedalign <queries.faa> <db.faa> <out.tsv> <threads>\n";
        return 2;
    }
    const char* qpath = argv[1];
    const char* dpath = argv[2];
    const char* opath = argv[3];
    int nthreads = 1;
    try { nthreads = std::stoi(argv[4]); } catch (...) { nthreads = 1; }
    if (nthreads < 1) nthreads = 1;

    std::vector<Seq> queries, db;
    if (!read_fasta(qpath, queries) || !read_fasta(dpath, db)) {
        std::cerr << "failed to read input FASTA\n";
        return 1;
    }
    if (queries.empty() || db.empty()) {
        std::ofstream out(opath);
        return 0;
    }

    Params params;
    params.k = 3;
    {
        long long pairs = (long long)queries.size() * (long long)db.size();
        params.ungapped_thresh = (pairs <= 1000000LL) ? 12 : (pairs <= 10000000LL ? 20 : 25);
    }
    params.ungapped_ext = 50;
    // Optional environment overrides for development tuning only.
    if (const char* v = std::getenv("SEED_UNGAPPED_THRESH")) params.ungapped_thresh = std::atoi(v);
    if (const char* v = std::getenv("SEED_K")) params.k = std::atoi(v);
    if (const char* v = std::getenv("SEED_UNGAPPED_EXT")) params.ungapped_ext = std::atoi(v);
    if (const char* v = std::getenv("GAP_OPEN")) g_gap_open = std::atoi(v);
    if (std::getenv("E_PER_TARGET")) g_e_per_target = 1;
    if (const char* v = std::getenv("ALIGN_MODE")) g_align_mode = std::atoi(v);
    if (const char* v = std::getenv("MATCH_BONUS")) g_match_bonus = std::atoi(v);
    if (const char* v = std::getenv("GAP_EXT")) g_gap_ext = std::atoi(v);
    if (const char* v = std::getenv("E_PER_TARGET")) { /* handled below via global */ }

    long long total_db_residues = 0;
    for (auto& s : db) total_db_residues += (long long)s.a.size();

    // Build reduced-alphabet k-mer index: code in [0, 20^k)
    const int K = params.k;
    int ncode = 1;
    for (int i = 0; i < K; ++i) ncode *= 20;
    std::vector<std::vector<std::pair<int,int>>> index(ncode);
    // Pre-size roughly: total positions / ncode
    for (auto& s : db) {
        // nothing
    }
    for (int di = 0; di < (int)db.size(); ++di) {
        const auto& a = db[di].a;
        for (int p = 0; p + K <= (int)a.size(); ++p) {
            int code = 0;
            bool ok = true;
            for (int t = 0; t < K; ++t) {
                int g = seed_group(a[p + t]);
                if (g < 0) { ok = false; break; }
                code = code * 20 + g;
            }
            if (ok) index[code].push_back({di, p});
        }
    }

    std::vector<std::vector<Hit>> results(queries.size());
    struct FeatRow { int target_idx; int raw; int align_len; int q_aligned; int t_aligned; int identities; int gaps; };
    std::vector<std::vector<FeatRow>> feature_results(queries.size());

    // Per-thread scratch, allocated inside worker.
    auto process_query = [&](int qi) {
        const Seq& q = queries[qi];
        int m = (int)q.a.size();
        std::vector<int> candidates;
        candidates.reserve(256);

        if (std::getenv("SEED_ALL")) {
            for (int di = 0; di < (int)db.size(); ++di) if (db[di].id != q.id) candidates.push_back(di);
        } else {
        if (std::getenv("SEED_DIAG2")) {
            std::vector<std::int64_t> keys;
            for (int p = 0; p + K <= m; ++p) {
                int code = 0; bool ok = true;
                for (int tt = 0; tt < K; ++tt) { int g = seed_group(q.a[p+tt]); if (g<0){ok=false;break;} code=code*20+g; }
                if (!ok) continue;
                for (auto& pr : index[code]) {
                    std::int64_t key = (std::int64_t)(std::uint32_t)pr.first << 32;
                    key |= (std::uint32_t)(pr.second - p + m);
                    keys.push_back(key);
                }
            }
            std::sort(keys.begin(), keys.end());
            std::vector<int> seen2(db.size(), 0);
            size_t idx=0;
            while (idx < keys.size()) {
                size_t j=idx; int di=(int)(keys[idx]>>32);
                while (j<keys.size() && (int)(keys[j]>>32)==di) ++j;
                bool cand=false;
                if (const char* wv = std::getenv("SEED_DIAG_WIN")) {
                    int need = std::atoi(wv);
                    size_t left=idx;
                    for (size_t right=idx; right<j; ++right) {
                        while ((std::uint32_t)keys[right] - (std::uint32_t)keys[left] > 4) ++left;
                        if ((int)(right-left+1) >= need) { cand=true; break; }
                    }
                } else {
                size_t run=idx;
                for (size_t tt=idx+1; tt<=j; ++tt) {
                    if (tt==j || (std::uint32_t)keys[tt] != (std::uint32_t)keys[tt-1]) {
                        if (tt-run >= 2) { cand=true; break; }
                        run=tt;
                    }
                }
                }
                if (cand && db[di].id != q.id && seen2[di]==0) { seen2[di]=1; candidates.push_back(di); }
                idx=j;
            }
            if (candidates.empty()) {
                for (int di=0; di<(int)db.size(); ++di) if (db[di].id!=q.id) candidates.push_back(di);
            }
        } else {
        // Exact 3-mer seed + ungapped BLOSUM extension.
        std::vector<int> seen(db.size(), 0);
        int seen_mark = 1;
        auto add_candidate = [&](int di) {
            if (di < 0 || di >= (int)db.size()) return;
            if (db[di].id == q.id) return; // nonself
            if (seen[di] == seen_mark) return;
            seen[di] = seen_mark;
            candidates.push_back(di);
        };
        auto ungapped_score = [&](int di, int dp, int p) -> int {
            const auto& d = db[di].a;
            int seed = 0;
            for (int t = 0; t < K; ++t) {
                int qa = q.a[p + t], da = d[dp + t];
                seed += (qa <= 19 && da <= 19) ? kBLOSUM62[qa][da] : 0;
            }
            int best_left = 0, cum = 0;
            int max_left = std::min({params.ungapped_ext, p, dp});
            for (int s = 1; s <= max_left; ++s) {
                int qa = q.a[p - s], da = d[dp - s];
                cum += (qa <= 19 && da <= 19) ? kBLOSUM62[qa][da] : 0;
                if (cum > best_left) best_left = cum;
                else if (cum < best_left - 12) break;
            }
            int best_right = 0; cum = 0;
            int max_right = std::min({params.ungapped_ext, m - (p + K), (int)d.size() - (dp + K)});
            for (int s = 1; s <= max_right; ++s) {
                int qa = q.a[p + K + s - 1], da = d[dp + K + s - 1];
                cum += (qa <= 19 && da <= 19) ? kBLOSUM62[qa][da] : 0;
                if (cum > best_right) best_right = cum;
                else if (cum < best_right - 12) break;
            }
            return seed + best_left + best_right;
        };
        auto has_second_seed = [&](int di, int dp, int p, int dist) -> bool {
            const auto& d = db[di].a;
            for (int off = -dist; off <= dist; ++off) {
                if (off == 0) continue;
                int p2 = p + off, dp2 = dp + off;
                if (p2 < 0 || dp2 < 0 || p2 + K > m || dp2 + K > (int)d.size()) continue;
                bool match = true;
                for (int tt = 0; tt < K; ++tt) if (q.a[p2+tt] != d[dp2+tt]) { match = false; break; }
                if (match) return true;
            }
            return false;
        };
        for (int p = 0; p + K <= m; ++p) {
            int code = 0; bool ok = true;
            for (int tt = 0; tt < K; ++tt) {
                int g = seed_group(q.a[p + tt]);
                if (g < 0) { ok = false; break; }
                code = code * 20 + g;
            }
            if (!ok) continue;
            for (auto& pr : index[code]) {
                int di = pr.first;
                if (db[di].id == q.id) continue;
                if (seen[di] == seen_mark) continue;
                if (std::getenv("SEED_TWO")) {
                    int dist = std::getenv("SEED_TWO_DIST") ? std::atoi(std::getenv("SEED_TWO_DIST")) : 30;
                    if (ungapped_score(di, pr.second, p) >= params.ungapped_thresh && has_second_seed(di, pr.second, p, dist)) add_candidate(di);
                } else if (ungapped_score(di, pr.second, p) >= params.ungapped_thresh) add_candidate(di);
            }
        }
        if (candidates.empty()) {
            // Relaxed second pass.
            seen_mark = 2;
            for (int p = 0; p + K <= m; ++p) {
                int code = 0; bool ok = true;
                for (int tt = 0; tt < K; ++tt) {
                    int g = seed_group(q.a[p + tt]);
                    if (g < 0) { ok = false; break; }
                    code = code * 20 + g;
                }
                if (!ok) continue;
                for (auto& pr : index[code]) {
                    int di = pr.first;
                    if (db[di].id == q.id) continue;
                    if (seen[di] == seen_mark) continue;
                    if (ungapped_score(di, pr.second, p) >= 10) add_candidate(di);
                }
            }
        }
        if (candidates.empty()) {
            for (int di = 0; di < (int)db.size(); ++di) add_candidate(di);
        }

        } // end diag2 else
        } // end seeding else
        // Smith-Waterman for candidates.
        std::vector<int> Hprev, Hcurr, Fprev, Fcurr, Ecurr;
        std::vector<Hit> hits;
        hits.reserve(candidates.size());
        const double lambda = 0.317;
        const double Kkarl = 0.041;
        for (int di : candidates) {
            const Seq& d = db[di];
            int n = (int)d.a.size();
            if (n == 0 || m == 0) continue;
            if ((int)Hprev.size() < n + 1) {
                Hprev.assign(n + 1, 0); Hcurr.assign(n + 1, 0);
                Fprev.assign(n + 1, 0); Fcurr.assign(n + 1, 0); Ecurr.assign(n + 1, 0);
            }
            int raw = (g_align_mode == 0) ? smith_waterman(q.a.data(), m, d.a.data(), n, Hprev, Hcurr, Fprev, Fcurr, Ecurr) : needleman_waterman(q.a.data(), m, d.a.data(), n, Hprev, Hcurr, Fprev, Fcurr, Ecurr);
            if (std::getenv("FEATURES_FILE")) {
                auto ft = smith_waterman_traceback(q.a.data(), m, d.a.data(), n);
                feature_results[qi].push_back({di, ft.raw, ft.align_len, ft.q_aligned, ft.t_aligned, ft.identities, ft.gaps});
            }
            if (g_align_mode == 0 && raw <= 0) continue;
            double bits = (lambda * (double)raw - std::log(Kkarl)) / std::log(2.0);
            double evalue = (double)m * (double)(g_e_per_target ? n : total_db_residues) * std::pow(2.0, -bits);
            if (!std::isfinite(evalue) || evalue < 0) evalue = 0.0;
            hits.push_back({di, bits, evalue});
        }
        std::sort(hits.begin(), hits.end(), [&](const Hit& a, const Hit& b) {
            if (a.evalue != b.evalue) return a.evalue < b.evalue;
            if (a.bits != b.bits) return a.bits > b.bits;
            return db[a.target_idx].id < db[b.target_idx].id;
        });
        // Transitive re-ranking: boost hits that also match the top seeds.
        {
            int Kseed = 2;
            int Ntop = 200;
            double alpha = 1.0;
            if (const char* v = std::getenv("TRANSITIVE_K")) Kseed = std::atoi(v);
            if (const char* v = std::getenv("TRANSITIVE_N")) Ntop = std::atoi(v);
            if (const char* v = std::getenv("TRANSITIVE_ALPHA")) alpha = std::atof(v);
            if (Kseed > 0 && (int)hits.size() > 1) {
                std::vector<int> seed_idx;
                for (auto& h : hits) {
                    if ((int)seed_idx.size() >= Kseed) break;
                    if (h.bits < 15) break;
                    seed_idx.push_back(h.target_idx);
                }
                if (!seed_idx.empty()) {
                    std::unordered_map<int,double> orig_by_target;
                    for (auto& h : hits) orig_by_target[h.target_idx] = h.bits;
                    std::vector<int> H2p, H2c, F2p, F2c, E2c;
                    int lim = std::min<int>(Ntop, (int)hits.size());
                    for (int hi = 0; hi < lim; ++hi) {
                        int best_seed_raw = 0;
                        for (int si : seed_idx) {
                            if (si == hits[hi].target_idx) continue;
                            const Seq& sseq = db[si];
                            int sn = (int)sseq.a.size();
                            if ((int)H2p.size() < sn + 1) {
                                H2p.assign(sn+1,0); H2c.assign(sn+1,0); F2p.assign(sn+1,0); F2c.assign(sn+1,0); E2c.assign(sn+1,0);
                            }
                            int r = smith_waterman(db[hits[hi].target_idx].a.data(), (int)db[hits[hi].target_idx].a.size(), sseq.a.data(), sn, H2p, H2c, F2p, F2c, E2c);
                            if (r > best_seed_raw) best_seed_raw = r;
                        }
                        double seed_bits = (lambda * (double)best_seed_raw - std::log(Kkarl)) / std::log(2.0);
                        double final_bits = orig_by_target[hits[hi].target_idx] + alpha * seed_bits;
                        hits[hi].bits = final_bits;
                        hits[hi].evalue = (double)m * (double)db[hits[hi].target_idx].a.size() * std::pow(2.0, -final_bits);
                        if (!std::isfinite(hits[hi].evalue) || hits[hi].evalue < 0) hits[hi].evalue = 0.0;
                    }
                    std::sort(hits.begin(), hits.end(), [&](const Hit& a, const Hit& b) {
                        if (a.evalue != b.evalue) return a.evalue < b.evalue;
                        if (a.bits != b.bits) return a.bits > b.bits;
                        return db[a.target_idx].id < db[b.target_idx].id;
                    });
                }
            }
        }
        if ((int)hits.size() > params.max_hits) hits.resize(params.max_hits);
        results[qi] = std::move(hits);
    };

    if (nthreads <= 1 || queries.size() <= 1) {
        for (size_t i = 0; i < queries.size(); ++i) process_query((int)i);
    } else {
        std::vector<std::thread> pool;
        std::atomic<size_t> next{0};
        auto worker = [&]() {
            while (true) {
                size_t i = next.fetch_add(1);
                if (i >= queries.size()) break;
                process_query((int)i);
            }
        };
        int nt = std::min<int>(nthreads, (int)queries.size());
        for (int t = 0; t < nt; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
    }

    if (const char* ff = std::getenv("FEATURES_FILE")) {
        std::ofstream fout(ff);
        for (size_t qi = 0; qi < queries.size(); ++qi)
            for (auto& fr : feature_results[qi])
                fout << queries[qi].id << '\t' << db[fr.target_idx].id << '\t' << fr.raw << '\t' << fr.align_len << '\t' << fr.q_aligned << '\t' << fr.t_aligned << '\t' << fr.identities << '\t' << fr.gaps << '\n';
    }
    if (const char* ff = std::getenv("FEATURES_FILE")) {
        std::ofstream fout(ff);
        for (size_t qi = 0; qi < queries.size(); ++qi)
            for (auto& fr : feature_results[qi])
                fout << queries[qi].id << '\t' << db[fr.target_idx].id << '\t' << fr.raw << '\t' << fr.align_len << '\t' << fr.q_aligned << '\t' << fr.t_aligned << '\t' << fr.identities << '\t' << fr.gaps << '\n';
    }
    std::ofstream out(opath);
    if (!out) return 1;
    char buf[256];
    for (size_t qi = 0; qi < queries.size(); ++qi) {
        for (auto& h : results[qi]) {
            std::snprintf(buf, sizeof(buf), "%.10g", h.evalue);
            std::string ev = buf;
            std::snprintf(buf, sizeof(buf), "%.3f", h.bits);
            out << queries[qi].id << '\t' << db[h.target_idx].id << '\t' << ev << '\t' << buf << '\n';
        }
    }
    return 0;
}

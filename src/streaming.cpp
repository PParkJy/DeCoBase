#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "streaming.h"

std::vector<uint16_t>* g_rel_sub      = nullptr;
std::vector<float>*    g_rel_rd_mm    = nullptr;
std::vector<float>*    g_rel_rd_nn    = nullptr;
std::vector<long>*     g_rel_last_mis = nullptr;

inline static double lse_merge(double a, double b) {
    if (!std::isfinite(a)) return b;
    if (!std::isfinite(b)) return a;
    double m = (a > b) ? a : b;
    return m + std::log(std::exp(a - m) + std::exp(b - m));
}

inline void bucket_push(bucket& B, double s) {
    if (!std::isfinite(s)) return;
    B.scores.push_back(s);
    if (s > B.max) B.max = s;
    B.lse = lse_merge(B.lse, s);
    B.n++;
}

static inline bool uptrend_from_signs(const std::vector<int>& sgn, int L, double up_ratio = 1) {
    if (L < 2 || sgn.empty()) return false;
    int have = (int)sgn.size(), win = std::min(have, L-1), inc = 0;
    for (int k = have - win; k < have; ++k) inc += (sgn[k] > 0);
    return inc >= (int)std::ceil(up_ratio * win);
}

double hmm::emit_log(vstate state, int j, char x) {
    if (x == 'N') return 0.0;
    int ai = alpha_index(x);
    if (ai < 0 || j < 1 || j > L_profile) return neg_inf();
    if (state == vstate::MATCH)     return log_eM[j][ai] - log_q[ai];
    if (state == vstate::INSERTION) return log_eI[j][ai] - log_q[ai];
    return 0.0;
}

namespace {
struct pick {
    double  score = -std::numeric_limits<double>::infinity();
    uint8_t code  = dpp::EMPTY;
    int n = 0;
    int ki[4], kj[4], ks[4];

    void push(double sc, int pi, int pj, int ps, uint8_t c) {
        for (int k = 0; k < n; ++k)
            if (ki[k] == pi && kj[k] == pj && ks[k] == ps) return;
        if (n < 4) { ki[n] = pi; kj[n] = pj; ks[n] = ps; ++n; }
        if (code == dpp::EMPTY || sc > score) { score = sc; code = c; }
    }
};
}

void hmm::dp_init() {
    std::vector<std::vector<dpp>>().swap(dp_prev);
    for (int k = 0; k < 2; ++k) {
        std::vector<dps>().swap(sc_row[k]);
        std::vector<dps>().swap(sc_col[k]);
    }
    dp_n = 0;
    dp_prev.assign(1, std::vector<dpp>(1));
    dp_prev[0][0].s[(int)vstate::MATCH] = dpp::START;
    sc_row[1].assign(1, dps{});
    sc_col[1].assign(1, dps{});
    sc_row[1][0].v[(int)vstate::MATCH] = 0.0;
    sc_col[1][0].v[(int)vstate::MATCH] = 0.0;
}

void hmm::dp_set(int i, int j, int s, double score, uint8_t code) {
    dp_prev[i][j].s[s] = code;
    if (i >= dp_n - 1) sc_row[i - (dp_n - 1)][j].v[s] = score;
    if (j >= dp_n - 1) sc_col[j - (dp_n - 1)][i].v[s] = score;
}

hmm::hmm()
    : diverge_index(-1), align_cycle(0), L_profile(0), alphabet_size(0),
      has_begin_to_M1(false), has_begin_to_D1(false), has_begin_to_I1(false),
      log_t_begin_M1(neg_inf()), log_t_begin_D1(neg_inf()), log_t_begin_I1(neg_inf())
{
    dp_init();
    set_alphabet({'A', 'C', 'G', 'T'});
}

void hmm::set_alphabet(const std::vector<char>& alpha) {
    alphabet      = alpha;
    alphabet_size = (int)alpha.size();
    alpha2idx.clear();
    for (int i = 0; i < alphabet_size; ++i) alpha2idx[alphabet[i]] = i;
}

int hmm::alpha_index(char x) const {
    auto it = alpha2idx.find(x);
    return (it == alpha2idx.end()) ? -1 : it->second;
}

void hmm::set_profile_length(int L) {
    if (L <= L_profile) return;
    int old_L = L_profile;
    L_profile  = L;

    if (old_L == 0) {
        log_t.assign(3, std::vector<std::vector<double>>(3, std::vector<double>(L_profile+1, neg_inf())));
        log_eM.assign(L_profile+1, std::vector<double>(alphabet_size, neg_inf()));
        log_eI.assign(L_profile+1, std::vector<double>(alphabet_size, neg_inf()));
        log_q.assign(alphabet_size, neg_inf());
        has_begin_to_M1 = has_begin_to_D1 = has_begin_to_I1 = false;
        log_t_begin_M1 = log_t_begin_D1 = log_t_begin_I1 = neg_inf();
        for (int a = 0; a < alphabet_size; ++a)
            set_background_log(a, std::log(1.0 / alphabet_size));
    } else {
        for (int f = 0; f < 3; ++f)
            for (int t = 0; t < 3; ++t)
                log_t[f][t].resize(L_profile+1, neg_inf());
        log_eM.resize(L_profile+1, std::vector<double>(alphabet_size, neg_inf()));
        log_eI.resize(L_profile+1, std::vector<double>(alphabet_size, neg_inf()));
    }

    auto lse3 = [](double a, double b, double c) {
        double m = std::max({a, b, c});
        return m + std::log(std::exp(a-m) + std::exp(b-m) + std::exp(c-m));
    };

    const int M = (int)vstate::MATCH;
    const int I = (int)vstate::INSERTION;
    const int D = (int)vstate::DELETION;

    int start_j = (old_L == 0) ? 1 : old_L + 1;
    for (int j = start_j; j <= L; ++j) {
        for (int a = 0; a < alphabet_size; ++a) {
            set_emission_log_M(j, a, std::log(1.0 / alphabet_size));
            set_emission_log_I(j, a, std::log(1.0 / alphabet_size));
        }
        {
            double lMI = log_MI;
            double lMD = log_MI;
            double lMM = std::log(1.0 - std::exp(lMI) - std::exp(lMD));
            double Z   = lse3(lMM, lMI, lMD);
            set_transition_log(M, M, j, lMM-Z);
            set_transition_log(M, I, j, lMI-Z);
            set_transition_log(M, D, j, lMD-Z);
        }
        {
            double lII = log_II;
            double lIM = 0.0;
            double Z   = lse3(lII, lIM, neg_inf());
            set_transition_log(I, I, j, lII-Z);
            set_transition_log(I, M, j, lIM-Z);
            set_transition_log(I, D, j, neg_inf());
        }
        {
            double lDD = log_II;
            double lDM = 0.0;
            double Z   = lse3(lDD, lDM, neg_inf());
            set_transition_log(D, D, j, lDD-Z);
            set_transition_log(D, M, j, lDM-Z);
            set_transition_log(D, I, j, neg_inf());
        }
    }

    if (old_L == 0) {
        double lBM = std::log(1.0 - std::exp(log_MI) - std::exp(log_MI));
        double lBI = log_MI;
        double lBD = log_MI;
        double ZB  = lse3(lBM, lBD, lBI);
        set_begin_transitions(lBM-ZB, lBD-ZB, lBI-ZB);
    }
}

void hmm::set_transition_log(int from, int to, int j, double logprob) {
    if (j >= 1 && j <= L_profile) log_t[from][to][j] = logprob;
}
void hmm::set_emission_log_M(int j, int a_idx, double logprob) {
    if (j >= 1 && j <= L_profile && a_idx >= 0 && a_idx < alphabet_size)
        log_eM[j][a_idx] = logprob;
}
void hmm::set_emission_log_I(int j, int a_idx, double logprob) {
    if (j >= 1 && j <= L_profile && a_idx >= 0 && a_idx < alphabet_size)
        log_eI[j][a_idx] = logprob;
}
void hmm::set_background_log(int a_idx, double logprob) {
    if (a_idx >= 0 && a_idx < alphabet_size) log_q[a_idx] = logprob;
}
void hmm::set_begin_transitions(double lM, double lD, double lI) {
    has_begin_to_M1 = true; log_t_begin_M1 = lM;
    has_begin_to_D1 = true; log_t_begin_D1 = lD;
    has_begin_to_I1 = true; log_t_begin_I1 = lI;
}

double hmm::transition_log(vstate from, vstate to, int j) {
    if (j < 1 || j > L_profile) return neg_inf();
    return log_t[(int)from][(int)to][j];
}

void hmm::add_bases_masked(char ref_base, char read_base, bool ref_known, int ref_cycle)
{
    align_cycle++;

    if (diverge_index == -1) {
        if (ref_known && ref_base != read_base) {
            diverge_index = ref_cycle;
            seq1.clear();
            seq2.clear();
        } else {
            return;
        }
    }

    const char ref_sym = ref_known ? ref_base : 'N';
    seq1 += ref_sym;
    seq2 += read_base;

    int i_new = (int)seq2.length();
    int j_new = (int)seq1.length();
    if (j_new > L_profile) set_profile_length(j_new);

    if (ref_known) {
        int ai = alpha_index(ref_base);
        double match_log    = std::log(1.0 - eps_emission);
        double mismatch_log = std::log(eps_emission / (alphabet_size - 1));
        for (int a = 0; a < alphabet_size; ++a) {
            set_emission_log_M(j_new, a, (a == ai) ? match_log : mismatch_log);
            set_emission_log_I(j_new, a, log_q[a]);
        }
    } else {
        for (int a = 0; a < alphabet_size; ++a) {
            set_emission_log_M(j_new, a, log_q[a]);
            set_emission_log_I(j_new, a, log_q[a]);
        }
    }

    dp_extend(i_new, j_new);
}

void hmm::add_bases(char ref_base, char read_base, int ref_cycle) {
    align_cycle++;

    if (diverge_index == -1 && ref_base != read_base) {
        diverge_index = ref_cycle;
        seq1.clear(); seq2.clear();
    }
    if (diverge_index == -1) return;

    seq1 += ref_base;
    seq2 += read_base;

    int i_new = (int)seq2.length();
    int j_new = (int)seq1.length();
    if (j_new > L_profile) set_profile_length(j_new);

    int ai = alpha_index(ref_base);
    double match_log    = std::log(1.0 - eps_emission);
    double mismatch_log = std::log(eps_emission / (alphabet_size - 1));
    for (int a = 0; a < alphabet_size; ++a) {
        set_emission_log_M(j_new, a, (a == ai) ? match_log : mismatch_log);
        set_emission_log_I(j_new, a, log_q[a]);
    }

    dp_extend(i_new, j_new);
}

void hmm::dp_extend(int i_new, int j_new) {
    const int M = (int)vstate::MATCH;
    const int I = (int)vstate::INSERTION;
    const int D = (int)vstate::DELETION;

    if (i_new != j_new || i_new != dp_n + 1)
        throw std::logic_error("dp_extend: expected i_new == j_new == dp_n + 1");

    if ((int)dp_prev.size() <= i_new) dp_prev.resize(i_new + 1);
    for (int i = 0; i <= i_new; ++i) {
        auto& row = dp_prev[i];
        if ((int)row.size() <= j_new) {
            if ((int)row.capacity() < j_new + 1) row.reserve(j_new + 1 + 15);
            row.resize(j_new + 1);
        }
    }

    dp_n = i_new;
    sc_row[0].swap(sc_row[1]);
    sc_row[0].resize(j_new + 1);
    sc_row[1].assign(j_new + 1, dps{});
    sc_col[0].swap(sc_col[1]);
    sc_col[0].resize(i_new + 1);
    sc_col[1].assign(i_new + 1, dps{});

    for (int jj = std::max(1, last_j+1); jj <= j_new; ++jj) {
        pick pk;
        if (jj == 1) {
            if (has_begin_to_D1) pk.push(log_t_begin_D1, 0, 0, M, dpp::BEGIN);
        } else if (dp_has(0, jj-1, D)) {
            double tr = transition_log(vstate::DELETION, vstate::DELETION, jj);
            if (std::isfinite(tr)) pk.push(dp_score(0, jj-1, D) + tr, 0, jj-1, D, D);
        }
        dp_set(0, jj, D, pk.score, pk.code);
    }

    for (int ii = std::max(1, last_i+1); ii <= i_new; ++ii) {
        pick pk;
        double e = emit_log(vstate::INSERTION, 1, seq2[ii-1]);
        if (!std::isfinite(e)) continue;
        if (ii == 1) {
            if (has_begin_to_I1) pk.push(log_t_begin_I1 + e, 0, 0, M, dpp::BEGIN);
        } else if (dp_has(ii-1, 0, I)) {
            double tr = transition_log(vstate::INSERTION, vstate::INSERTION, 1);
            if (std::isfinite(tr)) pk.push(dp_score(ii-1, 0, I) + tr + e, ii-1, 0, I, I);
        }
        dp_set(ii, 0, I, pk.score, pk.code);
    }

    auto push_from = [&](pick& pk, int pi, int pj, vstate to, int jt, double e) {
        for (int ps = 0; ps < 3; ++ps) {
            if (!dp_has(pi, pj, ps)) continue;
            double tr = transition_log((vstate)ps, to, jt);
            if (!std::isfinite(tr)) continue;
            pk.push(dp_score(pi, pj, ps) + tr + e, pi, pj, ps, (uint8_t)ps);
        }
    };
    auto push_from_del = [&](pick& pk, int pi, int pj, int jt) {
        for (int ps = 0; ps < 3; ++ps) {
            if (!dp_has(pi, pj, ps)) continue;
            double tr = transition_log((vstate)ps, vstate::DELETION, jt);
            if (!std::isfinite(tr)) continue;
            pk.push(dp_score(pi, pj, ps) + tr, pi, pj, ps, (uint8_t)ps);
        }
    };

    for (int j = 1; j <= j_new - 1; ++j) {
        {
            pick pk;
            double e = emit_log(vstate::MATCH, j, seq2[i_new-1]);
            if (std::isfinite(e)) push_from(pk, i_new-1, j-1, vstate::MATCH, j, e);
            dp_set(i_new, j, M, pk.score, pk.code);
        }
        {
            pick pk;
            double e = emit_log(vstate::INSERTION, j, seq2[i_new-1]);
            if (std::isfinite(e)) push_from(pk, i_new-1, j, vstate::INSERTION, j, e);
            dp_set(i_new, j, I, pk.score, pk.code);
        }
        {
            pick pk;
            push_from_del(pk, i_new, j-1, j);
            dp_set(i_new, j, D, pk.score, pk.code);
        }
    }

    for (int i = 1; i <= i_new - 1; ++i) {
        {
            pick pk;
            double e = emit_log(vstate::MATCH, j_new, seq2[i-1]);
            if (std::isfinite(e)) push_from(pk, i-1, j_new-1, vstate::MATCH, j_new, e);
            dp_set(i, j_new, M, pk.score, pk.code);
        }
        {
            pick pk;
            double e = emit_log(vstate::INSERTION, j_new, seq2[i-1]);
            if (std::isfinite(e)) push_from(pk, i-1, j_new, vstate::INSERTION, j_new, e);
            dp_set(i, j_new, I, pk.score, pk.code);
        }
        {
            pick pk;
            push_from_del(pk, i, j_new-1, j_new);
            dp_set(i, j_new, D, pk.score, pk.code);
        }
    }

    if (i_new > 0 && j_new > 0) {
        pick pk;
        double e = emit_log(vstate::MATCH, j_new, seq2[i_new-1]);
        if (std::isfinite(e)) {
            push_from(pk, i_new-1, j_new-1, vstate::MATCH, j_new, e);
            if (i_new == 1 && j_new == 1 && has_begin_to_M1)
                pk.push(log_t_begin_M1 + e, 0, 0, M, dpp::BEGIN);
        }
        dp_set(i_new, j_new, M, pk.score, pk.code);
    }
    if (i_new > 0) {
        pick pk;
        const int jt = std::max(1, j_new);
        double e = emit_log(vstate::INSERTION, jt, seq2[i_new-1]);
        if (std::isfinite(e)) {
            if (i_new == 1 && j_new == 1 && has_begin_to_I1)
                pk.push(log_t_begin_I1 + e, 0, 0, M, dpp::BEGIN);
            push_from(pk, i_new-1, j_new, vstate::INSERTION, jt, e);
        }
        dp_set(i_new, j_new, I, pk.score, pk.code);
    }
    if (j_new > 0) {
        pick pk;
        push_from_del(pk, i_new, j_new-1, j_new);
        if (i_new == 0 && j_new == 1 && has_begin_to_D1)
            pk.push(log_t_begin_D1, 0, 0, M, dpp::BEGIN);
        dp_set(i_new, j_new, D, pk.score, pk.code);
    }

    last_i = i_new;
    last_j = j_new;
}

void hmm::traceback(int i, int j, int state,
                                          std::string& ref_align, std::string& read_align) {
    ref_align.clear(); read_align.clear();
    std::vector<std::pair<int,int>> path;
    std::vector<vstate> states;

    while (i > 0 || j > 0) {
        if (!dp_has(i, j, state)) break;
        path.push_back({i, j});
        states.push_back((vstate)state);
        const uint8_t c = dp_prev[i][j].s[state];
        if (c == dpp::START) break;
        if (c == dpp::BEGIN) { i = 0; j = 0; state = (int)vstate::MATCH; continue; }
        if      (state == (int)vstate::MATCH)     { --i; --j; }
        else if (state == (int)vstate::INSERTION) { --i; }
        else                                            { --j; }
        state = c;
    }

    for (int k = (int)path.size()-1; k >= 0; --k) {
        vstate s = states[k];
        int ci = path[k].first, cj = path[k].second;
        if (s == vstate::MATCH) {
            if (ci > 0 && cj > 0) { ref_align += seq1[cj-1]; read_align += seq2[ci-1]; }
        } else if (s == vstate::INSERTION) {
            if (ci > 0) { ref_align += '-'; read_align += seq2[ci-1]; }
        } else {
            if (cj > 0) { ref_align += seq1[cj-1]; read_align += '-'; }
        }
    }
}

aln hmm::get_best_path() {
    int i = (int)seq2.length(), j = (int)seq1.length();
    int best_state = -1;
    double best_score = neg_inf();
    for (int s = 0; s < 3; ++s)
        if (dp_has(i, j, s) && dp_score(i, j, s) > best_score) {
            best_score = dp_score(i, j, s);
            best_state = s;
        }
    if (best_state == -1) return aln{};

    std::string ref_align, read_align;
    traceback(i, j, best_state, ref_align, read_align);

    aln result;
    result.ref_alignment  = ref_align;
    result.read_alignment = read_align;
    result.i = i; result.j = j;
    result.score = (int)std::llround(best_score);
    result.id = 0;
    if      (best_state == 1) result.gs = aln::INS;
    else if (best_state == 2) result.gs = aln::DEL;
    else                      result.gs = aln::NONE;
    return result;
}

stepsplit hmm::incoming_split_at_current(int topN) {
    stepsplit si;
    int i = (int)seq2.length(), j = (int)seq1.length();
    if (i < 0 || j < 0 || (int)dp_prev.size() <= i || (int)dp_prev[i].size() <= j) return si;
    collect_incoming_split(i, j, vstate::MATCH,     si.M, topN);
    collect_incoming_split(i, j, vstate::INSERTION, si.I, topN);
    collect_incoming_split(i, j, vstate::DELETION,  si.D, topN);
    return si;
}

void hmm::collect_incoming_split(int i, int j, vstate to,
                                                       insplit& out, int)
{
    out = insplit{};
    auto handle_from = [&](int s_from, int pi, int pj, double tr, double e) {
        if (pi < 0 || pj < 0) return;
        if (!dp_has(pi, pj, s_from)) return;
        double sc = dp_score(pi, pj, s_from) + tr + e;
        if      (s_from == (int)vstate::MATCH)     bucket_push(out.fromM, sc);
        else if (s_from == (int)vstate::INSERTION) bucket_push(out.fromI, sc);
        else                                              bucket_push(out.fromD, sc);
    };

    if (to == vstate::MATCH) {
        if (i > 0 && j > 0) {
            double e = emit_log(vstate::MATCH, j, seq2[i-1]);
            if (std::isfinite(e)) {
                for (int s = 0; s < 3; ++s) {
                    double tr = transition_log((vstate)s, vstate::MATCH, j);
                    if (std::isfinite(tr)) handle_from(s, i-1, j-1, tr, e);
                }
                if (i == 1 && j == 1 && has_begin_to_M1) bucket_push(out.fromBEGIN, log_t_begin_M1 + e);
            }
        }
    } else if (to == vstate::INSERTION) {
        if (i > 0) {
            int jj = std::max(1, j);
            double e = emit_log(vstate::INSERTION, jj, seq2[i-1]);
            if (std::isfinite(e)) {
                for (int s = 0; s < 3; ++s) {
                    double tr = transition_log((vstate)s, vstate::INSERTION, jj);
                    if (std::isfinite(tr)) handle_from(s, i-1, j, tr, e);
                }
                if (i == 1 && j == 1 && has_begin_to_I1) bucket_push(out.fromBEGIN, log_t_begin_I1 + e);
            }
        }
    } else {
        if (j > 0) {
            for (int s = 0; s < 3; ++s) {
                double tr = transition_log((vstate)s, vstate::DELETION, j);
                if (std::isfinite(tr)) handle_from(s, i, j-1, tr, 0.0);
            }
            if (i == 0 && j == 1 && has_begin_to_D1) bucket_push(out.fromBEGIN, log_t_begin_D1);
        }
    }
}

void hmm::update_incoming_deltas(const stepsplit& si) {
    std::vector<double> curr9 = {
        si.M.fromM.lse, si.M.fromI.lse, si.M.fromD.lse,
        si.I.fromM.lse, si.I.fromI.lse, si.I.fromD.lse,
        si.D.fromM.lse, si.D.fromI.lse, si.D.fromD.lse
    };

    auto safe = [](double x){ return std::isfinite(x) ? x : -INFINITY; };
    beststep_delta.cur_MM.push_back(safe(curr9[0]));
    beststep_delta.cur_IM.push_back(safe(curr9[3]));
    beststep_delta.cur_DM.push_back(safe(curr9[6]));
    beststep_delta.cur_II.push_back(safe(curr9[4]));
    beststep_delta.cur_DD.push_back(safe(curr9[8]));

    std::vector<int>* targets[] = {
        &beststep_delta.MM, &beststep_delta.MI, &beststep_delta.MD,
        &beststep_delta.IM, &beststep_delta.II, &beststep_delta.ID,
        &beststep_delta.DM, &beststep_delta.DI, &beststep_delta.DD
    };

    if (beststep_delta.prev9.empty()) {
        beststep_delta.prev9 = curr9;
        for (auto* v : targets) v->push_back(0);
        return;
    }

    for (int k = 0; k < 9; ++k) {
        double a = curr9[k], b = beststep_delta.prev9[k];
        int sgn = 0;
        if      ( std::isfinite(a) && !std::isfinite(b)) sgn = 1;
        else if (!std::isfinite(a) && !std::isfinite(b)) sgn = 0;
        else if ( std::isfinite(a) &&  std::isfinite(b)) sgn = (a > b) ? 1 : 0;
        targets[k]->push_back(sgn);
    }
    beststep_delta.prev9 = curr9;
}

void hmm::update_realtime_flag() {
    int cyc = align_cycle;
    if (cyc <= 0) return;



    int idx = (int)beststep_delta.cur_MM.size() - 1;
    if (idx < 0) return;

    double bm = beststep_delta.cur_MM[idx];
    double bd = std::max(beststep_delta.cur_II[idx], beststep_delta.cur_IM[idx]);
    double bi = std::max(beststep_delta.cur_DD[idx], beststep_delta.cur_DM[idx]);

    bool mm_b  = (bm >= bd) && (bm >= bi);
    bool del_b = (bd >  bm) && (bd >= bi);
    bool ins_b = (bi >  bm) && (bi >  bd);

    bool up_MM = false, up_del = false, up_ins = false, mm_dom = false;

    if (cyc < w) {
        up_MM  = uptrend_from_signs(beststep_delta.MM, w, 1.0);
        up_del = uptrend_from_signs(beststep_delta.II, w, 1.0)
              || uptrend_from_signs(beststep_delta.IM, w, 1.0);
        up_ins = uptrend_from_signs(beststep_delta.DD, w, 1.0)
              || uptrend_from_signs(beststep_delta.DM, w, 1.0);
        mm_dom = (bm > bd + margin_norm) && (bm > bi + margin_norm);

        bool early_normal = up_MM  && mm_b  && (bm > (bd + bi) / 2.0 + early_margin);
        bool early_del    = up_del && del_b && (bd > (bm + bi) / 2.0 + early_margin);
        bool early_ins    = up_ins && ins_b && (bi > (bm + bd) / 2.0 + early_margin);

        if (early_normal) {
            rt_flag = rflag::NORMAL;
        } else if (early_del) {
            rt_flag = rflag::DEL;
        } else if (early_ins) {
            rt_flag = rflag::INS;
        } else if (rt_flag == rflag::TRACK     || rt_flag == rflag::TEMP      ||
                   rt_flag == rflag::TRACK_DEL || rt_flag == rflag::TRACK_INS ||
                   rt_flag == rflag::TRACK_NORM) {
            if      (del_b && up_del)          rt_flag = rflag::TRACK_DEL;
            else if (ins_b && up_ins)          rt_flag = rflag::TRACK_INS;
            else if (mm_b  && up_MM && mm_dom) rt_flag = rflag::TRACK_NORM;
            else                               rt_flag = rflag::TRACK;
        }
        return;
    }

    bool is_phase1 = (cyc == w) && (rt_flag == rflag::TRACK);
    bool is_phase2 = (cyc >  w) &&
                     (rt_flag == rflag::TRACK     || rt_flag == rflag::TEMP      ||
                      rt_flag == rflag::TRACK_DEL || rt_flag == rflag::TRACK_INS ||
                      rt_flag == rflag::TRACK_NORM);

    if (!is_phase1 && !is_phase2) {
        return;
    }

    double r_mm  = (cyc == w) ? 1.0 : mm_mono_th;
    double r_del = (cyc == w) ? 1.0 : mono_th;
    int    win   = (cyc == w) ? w   : SW;

    up_MM  = uptrend_from_signs(beststep_delta.MM, win, r_mm);
    up_del = uptrend_from_signs(beststep_delta.II, win, r_del)
          || uptrend_from_signs(beststep_delta.IM, win, r_del);
    up_ins = uptrend_from_signs(beststep_delta.DD, win, r_del)
          || uptrend_from_signs(beststep_delta.DM, win, r_del);
    mm_dom = (bm > bd + margin_norm) && (bm > bi + margin_norm);

    if (cyc > w) {
        bool early_normal = up_MM  && mm_b  && (bm > (bd + bi) / 2.0 + early_margin);
        bool early_del    = up_del && del_b && (bd > (bm + bi) / 2.0 + early_margin);
        bool early_ins    = up_ins && ins_b && (bi > (bm + bd) / 2.0 + early_margin);

        if (early_normal) {
            rt_flag = rflag::NORMAL;
            return;
        } else if (early_del) {
            rt_flag = rflag::DEL;
            return;
        } else if (early_ins) {
            rt_flag = rflag::INS;
            return;
        }
    }

    rflag this_flag = rflag::TEMP;
    if      (del_b && up_del)          this_flag = rflag::TRACK_DEL;
    else if (ins_b && up_ins)          this_flag = rflag::TRACK_INS;
    else if (mm_b  && up_MM && mm_dom) this_flag = rflag::TRACK_NORM;

    int cc = (cyc == w) ? 1 : confirm_cycles;

    if      (this_flag == rflag::TRACK_DEL)  { consec_del++;  consec_ins  = 0; consec_norm = 0; }
    else if (this_flag == rflag::TRACK_INS)  { consec_ins++;  consec_del  = 0; consec_norm = 0; }
    else if (this_flag == rflag::TRACK_NORM) { consec_norm++; consec_del  = 0; consec_ins  = 0; }
    else                                        { consec_del = 0; consec_ins = 0; consec_norm = 0; }

    if      (consec_del  >= cc) { if (bd > bm) rt_flag = rflag::DEL;    else { consec_del  = 0; rt_flag = rflag::TRACK_DEL;  } }
    else if (consec_ins  >= cc) { if (bi > bm) rt_flag = rflag::INS;    else { consec_ins  = 0; rt_flag = rflag::TRACK_INS;  } }
    else if (consec_norm >= cc) { if (mm_b)    rt_flag = rflag::NORMAL; else { consec_norm = 0; rt_flag = rflag::TRACK_NORM; } }
    else                         rt_flag = this_flag;

    if (cyc > w && rt_flag == rflag::TEMP) {
        int elapsed = align_cycle - 1;
        int deadline = (int)(window_ext + n_extensions * window_ext);
        if (elapsed >= deadline) {
            n_extensions++;
            if (n_extensions > n_ext) {
                rt_flag = rflag::CONT;
            }
        }
    }
}


int window_edit_distance(const std::vector<char>& a, const std::vector<char>& b, int limit) {
    const int n = (int)a.size(), m = (int)b.size();
    std::vector<int> prev(m + 1), cur(m + 1);
    for (int j = 0; j <= m; ++j) prev[j] = j;
    for (int i = 1; i <= n; ++i) {
        cur[0] = i;
        int row_min = cur[0];
        for (int j = 1; j <= m; ++j) {
            const bool same = (a[i-1] == b[j-1]) || a[i-1] == 'N' || b[j-1] == 'N';
            cur[j] = std::min({prev[j] + 1, cur[j-1] + 1, prev[j-1] + (same ? 0 : 1)});
            row_min = std::min(row_min, cur[j]);
        }
        if (row_min > limit) return limit + 1;
        std::swap(prev, cur);
    }
    return prev[m];
}

bool apply_indel_correction_with_reset(int cluster_idx, const aln& correction_path,
                                      int start_cycle,
                                      std::vector<std::vector<char>>& fix_sequences,
                                      std::vector<int>& phase_offset, int ncycles,
                                      std::vector<itrack>& trackers,
                                      const std::function<int(int)>& L2G,
                                      int* out_ins, int* out_del)
{
    if (out_ins) *out_ins = 0;
    if (out_del) *out_del = 0;
    auto& sequence = fix_sequences[cluster_idx];
    const int start_pos_before = start_cycle;
    const auto seq_before = sequence;

    int first_indel_idx = -1, last_match_idx = -1;
    for (size_t i = 0; i < correction_path.read_alignment.size(); ++i) {
        char read_char = correction_path.read_alignment[i];
        char ref_char = correction_path.ref_alignment[i];
        if (first_indel_idx == -1) {
            if ((read_char == '-' && ref_char != '-') || (read_char != '-' && ref_char == '-'))
                first_indel_idx = i;
        }
        if (read_char != '-' && ref_char != '-') last_match_idx = i;
    }

    if (first_indel_idx == -1) { trackers[cluster_idx].cleanup(); return false; }

    int correction_end = (last_match_idx != -1) ? last_match_idx : (int)correction_path.read_alignment.size() - 1;
    int pos = start_pos_before, ref_pos = start_cycle, read_pos_abs = start_cycle;
    int insertions = 0, deletions = 0;

    for (size_t i = 0; i < correction_path.read_alignment.size(); ++i) {
        char read_char = correction_path.read_alignment[i];
        char ref_char = correction_path.ref_alignment[i];
        bool should_correct = ((int)i >= first_indel_idx && (int)i <= correction_end);

        if (read_char == '-' && ref_char != '-') {
            if (should_correct) { safe_sequence_insert(sequence, pos, '-'); deletions++; }

            pos++; ref_pos++;
        } else if (read_char != '-' && ref_char == '-') {
            if (should_correct) { safe_sequence_erase(sequence, pos); insertions++; }
            else pos++;
            read_pos_abs++;
        } else { pos++; ref_pos++; read_pos_abs++; }
    }

    phase_offset[cluster_idx] += (deletions - insertions);
    trackers[cluster_idx].cleanup();
    if (out_ins) *out_ins = insertions;
    if (out_del) *out_del = deletions;

    return true;
}

int process_cluster_indel_correction(int target_cl, int cycle, int ref_cycle, int ol,
                                     char decoded_base, char observed_base,
                                     std::vector<itrack>& trackers,
                                     std::vector<std::vector<char>>& fix_sequences,
                                     std::vector<int>& phase_offset,
                                     std::vector<uint8_t>& retired,
                                     cstats& stats,
                                     const std::function<int(int)>& L2G,
                                     int ncycles,
                                     char** dec_seq,
                                     const std::vector<uint8_t>& decoded_ok,
                                     const pconfig& pcfg,
                                     std::vector<std::vector<int>>& valid_cl,
                                     std::vector<int>& selected,
                                     std::vector<char>& mark,
                                     std::vector<int>& invalid_read,
                                     bool retire_high,
                                     int now_cycle,
                                     bool is_replay,
                                     bool direct_index)
{
    auto& tracker = trackers[target_cl];
    bool is_mismatch = is_base_mismatch(decoded_base, observed_base);

    if (!tracker.active && is_mismatch) {
        tracker.start_tracking(ref_cycle, pcfg);
        tracker.mis_num += 1;
    }

    if (tracker.active) {
        tracker.add_observation(decoded_base, observed_base, ref_cycle);

        if (tracker.classification_final) {
            if (tracker.current_state == NORMAL) {
                stats.record_classification(tracker);
                stats.n_corr_sub++;
                rel_count_sub(target_cl);
                for (int c = tracker.first_mismatch_cycle; c <= ref_cycle; ++c) {
                    if (!decoded_ok[c]) continue;
                    int corrected_pos = direct_index ? c : c + phase_offset[target_cl];
                    if (corrected_pos >= 0 && corrected_pos < (int)fix_sequences[target_cl].size()) {
                        fix_sequences[target_cl][corrected_pos] = dec_seq[c][ol];
                    }
                }
                trackers[target_cl].cleanup();
                return 1;
            }
            else if (tracker.current_state == CONTAMINATED && !retire_high) {
                stats.record_classification(tracker);
                stats.n_high_error_kept++;
                rel_count_sub(target_cl);
                trackers[target_cl].cleanup();
                return 1;
            }
            else if (tracker.current_state == CONTAMINATED) {
                auto& cl = valid_cl[ol];
                cl.erase(std::remove(cl.begin(), cl.end(), target_cl), cl.end());

                if (mark[target_cl]) {
                    mark[target_cl] = 0;
                    selected.erase(std::remove(selected.begin(), selected.end(), target_cl), selected.end());
                }

                invalid_read.erase(std::remove(invalid_read.begin(), invalid_read.end(), target_cl),
                                   invalid_read.end());
                retired[target_cl] = 1;
                stats.record_classification(tracker);
                stats.n_high_error_retired++;
                trackers[target_cl].cleanup();
                return 0;
            }
            else if (tracker.current_state == HOLD_DEL ||
                     tracker.current_state == HOLD_INS) {
                stats.record_classification(tracker);
                const bool is_del = (tracker.current_state == HOLD_DEL);
                aln best_path = tracker.aligner->get_best_path();
                int n_ins = 0, n_del = 0;
                apply_indel_correction_with_reset(
                    target_cl, best_path,
                    tracker.first_mismatch_cycle,
                    fix_sequences, phase_offset,
                    ncycles, trackers, L2G, &n_ins, &n_del);
                if (is_del) stats.n_corr_del++; else stats.n_corr_ins++;
                rel_reset_read(target_cl);
                return 1;
            }
        }
        else {
            const rflag f = tracker.aligner->rt_flag;
            if (f == rflag::TRACK_DEL ||
                f == rflag::TRACK_INS) {
                return 2;
            }
            if (tracker.suspicious &&
                (f == rflag::TRACK || f == rflag::TEMP)) {
                return 2;
            }
        }
    }

    return 1;
}

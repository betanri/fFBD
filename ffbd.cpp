// ffbd.cpp -- dedicated MCMC sampler for the fFBD model (README.md).
// C++17, standard library only. See README.md. Input file written by scripts/ffbd_convert.py.
//
// Model (matches RevBayes 1.3.2 dnBDSTP(rootAge|originAge, lambda, mu, psi, rho, r=0, taxa) inside dnConstrainedTopology):
// - FBD density as in BirthDeathSamplingTreatmentProcess::computeLnProbabilityTimes + lnProbTreeShape.
// - Each fossil age is uniform in its window (density 1/(max-min+2e-4), the same constant as the Rev window terms).
// - Mode "fast": rate_i ~ clock prior (default Exp(mean m); see lnRateTerm), m ~ Exp(10), b_obs_j ~ Normal(|sum rate_i*time_i|, se_j) (edges of the unrooted tree;
//   in tip dating the term is Poisson-shaped by default, --dna-terms).
// - Mode "control": no rates, no data.
// - Optional rate shifts (input keyword rate_shifts T1 T2 ..., or --rate-shifts T1,T2,...): piecewise-constant lambda_i, mu_i, psi_i
//   in K+1 intervals (SkyFBD; RevBayes dnBDSTP(..., timeline=v(T1,...))). Each free rate ~ Exp(10). shift_rates (or --shift-rates)
//   lists which of lambda, mu, psi vary across intervals (default all three); the others are one value shared by all intervals.
//   Without shifts the program is the constant-rate model above, with byte-identical output.
// - Diffusion of the rates through time (--rate-diffusion lambda,mu; fixed shift times only): the interval values of lambda and/or mu
//   follow a geometric Brownian motion from the oldest interval to the youngest (drift alpha, diffusion sigma; see lnDiffPath),
//   the clade-wide (all lineages share the rates) counterpart of the lineage-specific model of Quintero et al. (2025, Nat Ecol Evol).
// - Shift times can also be estimated: --rate-shifts free:K (K ordered times, uniform on one window, --shift-window lo,hi) or
//   lo:hi items (each time uniform in its own window; windows disjoint). --rate-shifts mass-extinctions gives fixed preset ages.
// - --ss-power fbd: stepping-stone with the power on the FBD density (marginal likelihood for comparing FBD rate models).
#include <algorithm>
#include <array>
#include <chrono>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <memory>

using namespace std;
static const double LN2 = 0.6931471805599453;
static const double LN2PI = 1.8378770664093453;

struct RNG {
    mt19937_64 e;
    explicit RNG(uint64_t s = 1) : e(s) {}
    inline double u() { return (e() >> 11) * (1.0 / 9007199254740992.0); }
    inline int below(int n) { return (int)(u() * n); }
    inline double normal() {
        double a = u(), b = u();
        if (a <= 0) a = 1e-300;
        return sqrt(-2 * log(a)) * cos(6.283185307179586 * b);
    }
    inline double gamma1(double a) { // Gamma(shape a >= 1, rate 1), Marsaglia and Tsang (2000)
        double d = a - 1.0 / 3.0, c = 1.0 / sqrt(9.0 * d);
        for (;;) { double z = normal(), v = 1.0 + c * z; if (v <= 0) continue; v = v * v * v; double w = u(); if (w <= 0) continue;
            if (log(w) < 0.5 * z * z + d - d * v + d * log(v)) return d * v; }
    }
};

// ---- FBD quantities (constant rate, r = 0), same formulae as RevBayes ----
struct FBD {
    double lam = 0, mu = 0, psi = 0, rho = 0, A = 0, B = 0, lnLam = 0, lnPsi = 0;
    void set(double l, double m, double p, double r) {
        lam = l; mu = m; psi = p; rho = r;
        A = sqrt((l - m - p) * (l - m - p) + 4 * l * p);
        B = ((1.0 - 2.0 * (1.0 - r)) * l + m + p) / A;
        lnLam = log(l); lnPsi = log(p);
    }
    inline double lnD(double t) const {
        if (t < DBL_EPSILON) return 0.0;
        double e = exp(-A * t);
        return 2.0 * LN2 - A * t - 2.0 * log(1.0 + B + e * (1.0 - B));
    }
    inline double lnE(double t) const {
        double e = exp(-A * t);
        double r = (1.0 + B - e * (1.0 - B)) / (1.0 + B + e * (1.0 - B));
        return log((lam + mu + psi - A * r) / (2.0 * lam));
    }
    // interval of a piecewise-constant process whose young end has extinction probability E0 (E0 = 1 - rho at the present)
    void setE(double l, double m, double p, double E0) {
        lam = l; mu = m; psi = p; rho = 1.0 - E0;
        A = sqrt((l - m - p) * (l - m - p) + 4 * l * p);
        B = ((1.0 - 2.0 * E0) * l + m + p) / A;
        lnLam = log(l); lnPsi = log(p);
    }
    inline double E(double t) const {
        double e = exp(-A * t);
        double r = (1.0 + B - e * (1.0 - B)) / (1.0 + B + e * (1.0 - B));
        return (lam + mu + psi - A * r) / (2.0 * lam);
    }
};

// ---- piecewise-constant ("skyline") FBD, r = 0, rho at the present only, no mass extinction or event sampling at the shifts.
// Shift ages T[0] < ... < T[K-1] (Myr before present) give K+1 intervals; interval i covers ages [T[i-1], T[i]) with T[-1] = 0,
// T[K] = infinity, and has its own lambda_i, mu_i, psi_i (i = 0 is the youngest). E (probability that a lineage leaves no sampled
// descendant) and D (probability density of the observed subtree along a lineage) are continuous at the shifts. Within interval i,
// E and D/D(T[i-1]) are the constant-rate solutions (FBD::E, FBD::lnD) in time since T[i-1], started from E(T[i-1]) (Stadler 2010 J Theor
// Biol Theorem 1; Stadler et al. 2013 PNAS; Gavryushkina et al. 2014 PLoS Comp Biol; RevBayes dnBDSTP with a timeline). So ln D(t) = C[i] + I[i].lnD(t - T[i-1]),
// with C[i] = ln D(T[i-1]) = sum over j < i of ln q_j(T[j] - T[j-1]); every lineage crossing a shift picks up the q_j factors through C.
// With K = 0 every function reduces to the constant-rate FBD above, evaluated by the same floating-point operations.
struct SkyFBD {
    int K = 0; vector<double> T; vector<FBD> I; vector<double> C; double rho = 0;
    bool off = false; // test only (--no-fbd, needs shifts): FBD density switched off, so the rates sample their Exp(10) prior
    void set(const vector<double> &l, const vector<double> &m, const vector<double> &p, double r) {
        rho = r; I.resize(K + 1); C.resize(K + 1);
        I[0].set(l[0], m[0], p[0], r); C[0] = 0.0;
        for (int i = 1; i <= K; i++) {
            double dt = T[i - 1] - (i >= 2 ? T[i - 2] : 0.0);
            I[i].setE(l[i], m[i], p[i], I[i - 1].E(dt));
            C[i] = C[i - 1] + I[i - 1].lnD(dt);
        }
    }
    inline int at(double t) const { int i = 0; while (i < K && t >= T[i]) i++; return i; }
    inline double lnD(double t) const {
        if (K == 0) return I[0].lnD(t);
        if (off) return 0.0;
        int i = at(t); return i == 0 ? I[0].lnD(t) : C[i] + I[i].lnD(t - T[i - 1]);
    }
    inline double lnE(double t) const {
        if (K == 0) return I[0].lnE(t);
        if (off) return 0.0;
        int i = at(t); return I[i].lnE(i == 0 ? t : t - T[i - 1]);
    }
    inline double lnLam(double t) const { return K == 0 ? I[0].lnLam : off ? 0.0 : I[at(t)].lnLam; }
    inline double lnPsi(double t) const { return K == 0 ? I[0].lnPsi : off ? 0.0 : I[at(t)].lnPsi; }
};

static inline double sq(double x) { return x * x; }
// Support of every branch rate: [1e-100, 1e100]. Every move that changes a rate rejects a proposal outside it, so all moves
// share one support and each is reversible on it.
static inline bool rateIn(double r) { return r >= 1e-100 && r <= 1e100; }

// ---- root prior ----
struct RootPrior {
    int type = 0; // 0 none (uniform improper never used), 1 normal(mean, sd), 2 uniform(min,max), 3 soft(min,max,sd,p), 4 offsetexp(min, mean) (MrBayes offsetexp), 5 offsetlognormal(min, mu, sigma): min + LogNormal(mu, sigma); 6 beta(min, max, A, B): min + (max - min) * Beta(A, B)
    double a = 0, b = 0, sd = 0, p = 0, ba = 1, bb = 1;
    double ln(double x) const {
        if (type == 6) { if (x <= a || x >= b) return -INFINITY; double u = (x - a) / (b - a);
            return (ba - 1) * log(u) + (bb - 1) * log(1 - u) - (lgamma(ba) + lgamma(bb) - lgamma(ba + bb)) - log(b - a); }
        if (type == 1) return -0.5 * LN2PI - log(sd) - 0.5 * sq((x - a) / sd);
        if (type == 2) return (x < a || x > b) ? -INFINITY : -log(b - a);
        if (type == 4) return x < a ? -INFINITY : -log(b - a) - (x - a) / (b - a);
        if (type == 5) { if (x <= a) return -INFINITY; double l = log(x - a); return -l - 0.5 * LN2PI - log(sd) - 0.5 * sq((l - b) / sd); }
        if (type == 3) {
            // Soft-bound uniform: probability p inside [a, b], uniform; 1 - p outside, split equally between two half-normal tails
            // (sd) beyond the bounds. Each tail has mass (1 - p)/2, so its density is (1 - p) * Normal(x; bound, sd); the whole
            // density integrates to 1. RevBayes 1.3.2 SoftBoundUniformNormalDistribution uses 1 - p/2 here, which puts mass
            // 1 - p/2 outside (36% after normalizing, for p = 0.95) and is not normalized; fFBD deliberately differs.
            if (x < a) return log(1.0 - p) + (-0.5 * LN2PI - log(sd) - 0.5 * sq((x - a) / sd));
            if (x > b) return log(1.0 - p) + (-0.5 * LN2PI - log(sd) - 0.5 * sq((x - b) / sd));
            return log(p) - log(b - a);
        }
        return 0.0;
    }
};

// ---- tunable proposal parameter ----
struct Tune {
    double val = 0.3; int att = 0, acc = 0; long totalAtt = 0, totalAcc = 0; int cycles = 0;
    void hit(bool a) { att++; if (a) acc++; totalAtt++; if (a) totalAcc++; }
    void adapt(double target, double lo, double hi) {
        if (att < 100) return;
        double r = (double)acc / att; cycles++;
        double step = (r - target) / sqrt((double)cycles);
        val *= exp(step); val = min(hi, max(lo, val));
        att = 0; acc = 0;
    }
};

enum MoveType { M_NODE, M_COUPLED, M_FOSAGE, M_REGRAFT_L, M_REGRAFT_G, M_COLLEXP, M_ROOT, M_ROOTC, M_ORIGIN,
                M_RATE, M_RATESCALE_JOINT, M_RATESCALE_ALL, M_MEAN, M_SIGMA, M_LAMBDA, M_MU, M_PSI, M_UPDOWN, M_SHIFT, M_SHIFTD, M_RELOC, M_UNIT, M_DIFFH, M_DIFFV, M_TSCALE, M_CSCALE,
                M_MRATE, M_MMEAN, M_MSIGMA, M_MJOINT, M_MALPHA, M_FCLADE, M_MAUX, M_MSIGNC, M_PRATE, M_PMEAN, M_PJOINT, M_MTIME, M_PAIR, N_MOVES };
static const int N_MOVES_CKP = 18; // moves whose counts the checkpoint stores in its main block (the shift-time move is stored with the shift times)
static const char *MOVE_NAMES[] = {"node_slide", "node_slide_coupled", "fossil_age", "regraft_local", "regraft_global",
    "collapse_expand", "root_slide", "root_slide_coupled", "origin_slide", "rate_scale", "rates_mean_joint_scale",
    "rates_vector_scale", "mean_rate_scale", "ucln_sigma_scale", "lambda_scale", "mu_scale", "psi_scale", "lambda_mu_updown", "shift_time", "shift_data", "shift_relocate", "regraft_clade", "diffusion_hyper", "diffusion_path_scale", "timescale_tree", "timescale_clade",
    "morph_rate", "morph_mean", "morph_sigma", "morph_joint", "morph_alpha", "regraft_fossil_clade", "morph_aux_rates", "morph_sigma_rates", "dna_piece_rate", "dna_piece_mean", "dna_piece_joint", "morph_time", "node_pair_coupled"};

struct Options {
    string input, prefix = "ffbd_run";
    uint64_t seed = 1; long gens = 1000000, printEvery = 1000, treeEvery = 10000, ckpEvery = 0, burnin = 0;
    string mode = ""; // "", "fast", "control"
    bool resume = false, check = false, noData = false, rbSA = false, logRates = false, logFossils = false, fixFbd = false; bool checkPerStep = false; bool noFbd = false;
    string dumpFile = ""; long dumpEvery = 0; string noMoves = "";
    string clock = ""; double hyperRate = -1, initHyper = -1;                     // --clock exp|ln|gam|igr|acln, --hyper-rate, --init-hyper
    int ssStones = 0; double ssAlpha = 0.3; long ssGens = 0, ssBurn = 0, ssEvery = 1000; // --ss K: stepping-stone with K+1 powers (Xie et al. 2011)
    string rateShifts = "", shiftRates = "";                                       // --rate-shifts T1,T2,... and --shift-rates lambda,mu,psi (override the input)
    string shiftWindow = "", ssPower = "data";                                     // --shift-window lo,hi (window of free:K shift times); --ss-power data|fbd
    string rateDiffusion = "", diffusionPrior = ""; double diffusionSigma = -1; // --diffusion-sigma X: sigma fixed at X
    //                             // --rate-diffusion lambda,mu|none and --diffusion-prior R,S (override the input)
    string evalShifts = "";                                                        // test option: print lnFBD for each line of shift times in a file ("-" = stdin)
    int heated = 0, threads = 0; double hottest = -1; string heatOn = ""; long swapEvery = -1; // Metropolis-coupled MCMC (--heated K); 0, -1, "": not given (heatedDefaults)
    bool tsTree = false, tsClade = false;                                          // --timescale-move [tree|clade|both] (off by default)
    bool pairMove = false;                                                         // --pair-move: node_pair_coupled (off by default)
    string dnaTerms = "auto";   // shape of each DNA term: auto (default: poisson in tip dating, normal otherwise), normal (Normal with the bootstrap error) or poisson (error grows with the length; TIP_DATING.md)
    int dnaPieces = -1;   // tip dating: one DNA rate per branch of the full tree, as RevBayes (-1 default: on with --clock exp and dna_tip_of; --dna-pieces 1, --no-dna-pieces 0)
    string morphClock = ""; double morphRatePrior = -1, morphHyperRate = -1;        // tip dating: --morph-clock strict|ln|igr, --morph-rate-prior R (mean rate ~ Exp(R)), --morph-hyper-rate
    string morphTime = "none"; double morphTimeSd = 1.5;   // tip dating: --morph-time none|trend|shift, --morph-time-sd S (the morphological rate changes through time)
};

// ---- exact likelihood of the morphological characters (tip dating with a morph_mk section; TIP_DATING.md) ----
// Mk model (Lewis 2001: Jukes-Cantor with K states) with discrete gamma rates across characters (C categories, the mean of each
// category, as RevBayes fnDiscretizeGamma), on the morphology block's rooted branches (morph_branches). Only variable characters
// (Mkv): each character's likelihood is divided by the probability that it is variable given which taxa were scored for it, the
// correction of RevBayes dnPhyloCTMC(coding="variable"). Branch length = morphological rate x time, in expected changes per
// character. Caching: each branch keeps the message it sends to its parent (two buffers); a proposal recomputes only the branches
// whose length changed and the branches above them, and commit() keeps the new buffers.
static double gammaP(double a, double x) {           // regularized lower incomplete gamma P(a, x)
    if (x <= 0) return 0.0;
    double gln = lgamma(a);
    if (x < a + 1.0) { double ap = a, del = 1.0 / a, s = del; for (int i = 0; i < 100000; i++) { ap += 1; del *= x / ap; s += del; if (fabs(del) < fabs(s) * 1e-15) break; } return s * exp(-x + a * log(x) - gln); }
    double b = x + 1.0 - a, c = 1.0 / 1e-300, d = 1.0 / b, h = d;
    for (int i = 1; i < 100000; i++) { double an = -i * (i - a); b += 2.0; d = an * d + b; if (fabs(d) < 1e-300) d = 1e-300; c = b + an / c; if (fabs(c) < 1e-300) c = 1e-300; d = 1.0 / d; double del = d * c; h *= del; if (fabs(del - 1.0) < 1e-15) break; }
    return 1.0 - exp(-x + a * log(x) - gln) * h;
}
static double gammaQuantile(double a, double p) {    // x with P(a, x) = p (shape a, rate 1), by bisection on log x
    double lo = -800, hi = log(a) + 5; while (gammaP(a, exp(hi)) < p) hi += 2;
    for (int i = 0; i < 200; i++) { double mid = 0.5 * (lo + hi); if (gammaP(a, exp(mid)) < p) lo = mid; else hi = mid; }
    return exp(0.5 * (lo + hi));
}
static vector<double> discreteGamma(double alpha, int C) {   // mean rate of each of C equal-probability categories, Gamma(alpha, alpha)
    if (C == 1) return {1.0};
    vector<double> cut(C + 1, 0.0), r(C); cut[C] = INFINITY;
    for (int i = 1; i < C; i++) cut[i] = gammaQuantile(alpha, (double)i / C);   // in units of the rate-1 gamma; rate alpha divides by alpha
    for (int i = 0; i < C; i++) { double hi = isinf(cut[i + 1]) ? 1.0 : gammaP(alpha + 1, cut[i + 1]), lo = gammaP(alpha + 1, cut[i]); r[i] = C * (hi - lo); }
    return r;
}
struct MkLik {
    // Patterns: identical characters merged. Mk is symmetric in the states, so in each pattern the states that no taxon shows are
    // interchangeable: they are pooled into one slot with multiplicity K - m (m = states seen). A pattern then needs w = m + 1 slots
    // (m if all K states are seen), not K. Patterns are grouped by width. Constant patterns for the correction: one per missing-data
    // mask (state 0, times K).
    bool on = false, variable = true; int K = 2, C = 4, NB = 0, NR = 0, NP = 0, NM = 0, Wmax = 2; size_t TOT = 0;
    vector<vector<int>> kids; vector<int> rootKids, post, leafRow;      // children of each branch, branches at the root, post-order, leaf row of a branch (-1 internal)
    vector<vector<uint32_t>> leaf;                                      // [leaf row][pattern] allowed slots (bitmask)
    vector<int> wid; vector<size_t> off;                                // width of each pattern and its offset in a branch block (doubles)
    vector<double> mult;                                                // [off[p] / C + slot] number of states in the slot
    vector<array<int, 3>> groups;                                       // width, first pattern, end
    vector<char> isReal; vector<double> w; vector<int> maskOf, dummyOf; // real pattern flag, weight, mask; pattern of each mask's constant pattern
    vector<double> rc, rcP, lenC, lenP; double alphaC = -1, alphaP = -1, lnC = 0, lnP = 0;
    vector<double> msg[2], scl[2];                                      // [buffer][branch * TOT + off[p] + c * w + slot], [buffer][branch * NP + p]
    vector<char> act, dirty, forceB; vector<int> dl; bool pend = false, init = false;   // force: recompute (its branches below changed; morph_free)
    vector<double> pa, pd, lp, corr, lenS;                              // scratch
    void setup(const vector<vector<uint32_t>> &rows, int nChar) {
        uint32_t all = K >= 32 ? 0xffffffffu : ((1u << K) - 1);
        int nl = (int)rows.size(); map<vector<uint32_t>, int> pat; vector<vector<uint32_t>> cols; vector<double> cw; vector<int> cm; map<vector<char>, int> mk;
        vector<vector<char>> masks;
        for (int i = 0; i < nChar; i++) {
            vector<uint32_t> col(nl); for (int r = 0; r < nl; r++) col[r] = rows[r][i] & all;
            auto it = pat.find(col);
            if (it == pat.end()) { pat[col] = (int)cols.size(); cols.push_back(col); cw.push_back(1.0);
                vector<char> m(nl); for (int r = 0; r < nl; r++) m[r] = col[r] == all;
                auto im = mk.find(m); if (im == mk.end()) { mk[m] = (int)masks.size(); masks.push_back(m); }
                cm.push_back(mk[m]); }
            else cw[it->second] += 1.0;
        }
        NR = (int)cols.size(); NM = variable ? (int)masks.size() : 0; NP = NR + NM;
        // every pattern (real, then constant): its seen states and its leaf column
        struct Pt { vector<int> seen; vector<uint32_t> col; bool real; double w; int mask; };
        vector<Pt> P(NP);
        for (int p = 0; p < NR; p++) { uint32_t u = 0; for (int r = 0; r < nl; r++) if (cols[p][r] != all) u |= cols[p][r];
            for (int s = 0; s < K; s++) if ((u >> s) & 1u) P[p].seen.push_back(s);
            P[p].col = cols[p]; P[p].real = true; P[p].w = cw[p]; P[p].mask = cm[p]; }
        for (int q = 0; q < NM; q++) { Pt &t = P[NR + q]; t.seen = {0}; t.col.resize(nl); for (int r = 0; r < nl; r++) t.col[r] = masks[q][r] ? all : 1u; t.real = false; t.w = 0; t.mask = q; }
        auto width = [&](const Pt &t) { int m = (int)t.seen.size(); return max(1, m + (m < K ? 1 : 0)); };
        vector<int> ord(NP); iota(ord.begin(), ord.end(), 0); stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return width(P[a]) < width(P[b]); });
        wid.assign(NP, 0); off.assign(NP, 0); isReal.assign(NP, 0); w.assign(NP, 0.0); maskOf.assign(NP, -1); dummyOf.assign(NM, -1);
        leaf.assign(nl, vector<uint32_t>(NP)); vector<double> mu; size_t o = 0; groups.clear(); Wmax = 1;
        for (int i = 0; i < NP; i++) {
            const Pt &t = P[ord[i]]; int wd = width(t), m = (int)t.seen.size(); wid[i] = wd; off[i] = o; o += (size_t)C * wd; Wmax = max(Wmax, wd);
            isReal[i] = t.real; w[i] = t.w; maskOf[i] = t.mask; if (!t.real) dummyOf[t.mask] = i;
            for (int s = 0; s < wd; s++) mu.push_back(s < m ? 1.0 : (double)(K - m));
            uint32_t allW = (1u << wd) - 1;
            for (int r = 0; r < nl; r++) { uint32_t c = t.col[r], mm = 0; if (c == all) mm = allW; else for (int k = 0; k < m; k++) if ((c >> t.seen[k]) & 1u) mm |= 1u << k; leaf[r][i] = mm; }
            if (groups.empty() || groups.back()[0] != wd) groups.push_back({wd, i, i + 1}); else groups.back()[2] = i + 1;
        }
        TOT = o; mult = mu;
        for (int b = 0; b < 2; b++) { msg[b].assign((size_t)NB * TOT, 0.0); scl[b].assign((size_t)NB * NP, 0.0); }
        act.assign(NB, 0); dirty.assign(NB, 0); forceB.assign(NB, 0); lenC.assign(NB, -1.0); lenP.assign(NB, 0.0);
    }
    // message of branch b into buffer o for patterns p0..p1 of width WT: M[c][s] = pd[c] tot + (pa[c] - pd[c]) B[c][s],
    // tot = sum over slots of mult x B; scaled per pattern when far from 1
    template <int WT, int CT> void branchMsgT(int b, int o, int p0, int p1, int Wr) {
        const int Wd = WT > 0 ? WT : Wr, Cd = CT > 0 ? CT : C;
        double *M = &msg[o][(size_t)b * TOT]; double *S = &scl[o][(size_t)b * NP];
        const bool isLeaf = leafRow[b] >= 0; const uint32_t *lm = isLeaf ? leaf[leafRow[b]].data() : nullptr;
        const int nk = (int)kids[b].size(); const double *Mk[8]; const double *Sk[8];
        if (!isLeaf) for (int i = 0; i < nk; i++) { int k = kids[b][i], kb = dirty[k] ? 1 - act[k] : act[k]; Mk[i] = &msg[kb][(size_t)k * TOT]; Sk[i] = &scl[kb][(size_t)k * NP]; }
        double Bv[64];
        for (int p = p0; p < p1; p++) {
            double sc = 0; const size_t of = off[p]; const double *mu = &mult[of / Cd];
            if (isLeaf) { uint32_t m = lm[p]; for (int c = 0; c < Cd; c++) for (int s = 0; s < Wd; s++) Bv[c * Wd + s] = (m >> s) & 1u ? 1.0 : 0.0; }
            else {
                for (int i = 0; i < Cd * Wd; i++) Bv[i] = Mk[0][of + i];
                sc = Sk[0][p];
                for (int k = 1; k < nk; k++) { for (int i = 0; i < Cd * Wd; i++) Bv[i] *= Mk[k][of + i]; sc += Sk[k][p]; }
            }
            double *Mp = M + of, mx = 0;
            for (int c = 0; c < Cd; c++) { double tot = 0; for (int s = 0; s < Wd; s++) tot += mu[s] * Bv[c * Wd + s];
                const double a = pa[c] - pd[c], d = pd[c] * tot;
                for (int s = 0; s < Wd; s++) { double v = d + a * Bv[c * Wd + s]; Mp[c * Wd + s] = v; if (v > mx) mx = v; } }
            if (mx > 0 && (mx < 1e-50 || mx > 1e50)) { for (int i = 0; i < Cd * Wd; i++) Mp[i] /= mx; sc += log(mx); }
            S[p] = sc;
        }
    }
    void branchMsg(int b, double len, const vector<double> &rr, int o) {
        pa.resize(C); pd.resize(C); double kk = (double)K;
        for (int c = 0; c < C; c++) { double e = exp(-kk / (kk - 1.0) * len * rr[c]); pa[c] = (1.0 + (kk - 1.0) * e) / kk; pd[c] = (1.0 - e) / kk; }
        for (auto &g : groups) {
            int wd = g[0], p0 = g[1], p1 = g[2];
            if (C == 4) { switch (wd) { case 1: branchMsgT<1, 4>(b, o, p0, p1, wd); continue; case 2: branchMsgT<2, 4>(b, o, p0, p1, wd); continue; case 3: branchMsgT<3, 4>(b, o, p0, p1, wd); continue;
                case 4: branchMsgT<4, 4>(b, o, p0, p1, wd); continue; case 5: branchMsgT<5, 4>(b, o, p0, p1, wd); continue; case 6: branchMsgT<6, 4>(b, o, p0, p1, wd); continue; } }
            if (C == 1) { switch (wd) { case 2: branchMsgT<2, 1>(b, o, p0, p1, wd); continue; case 3: branchMsgT<3, 1>(b, o, p0, p1, wd); continue; } }
            branchMsgT<0, 0>(b, o, p0, p1, wd);
        }
    }
    double rootLL() {   // from the messages of the root branches (pending buffers for dirty branches)
        lp.resize(NP); double R[64]; const double *Mr[8]; const double *Sr[8]; int nr = (int)rootKids.size();
        for (int i = 0; i < nr; i++) { int k = rootKids[i], ob = dirty[k] ? 1 - act[k] : act[k]; Mr[i] = &msg[ob][(size_t)k * TOT]; Sr[i] = &scl[ob][(size_t)k * NP]; }
        for (int p = 0; p < NP; p++) {
            const int n = C * wid[p]; const size_t of = off[p]; double sc = 0;
            for (int i = 0; i < n; i++) R[i] = 1.0;
            for (int k = 0; k < nr; k++) { for (int i = 0; i < n; i++) R[i] *= Mr[k][of + i]; sc += Sr[k][p]; }
            double t = 0; const double *mu = &mult[of / C];
            for (int c = 0; c < C; c++) for (int s = 0; s < wid[p]; s++) t += mu[s] * R[c * wid[p] + s];
            lp[p] = t > 0 ? log(t / (C * K)) + sc : -INFINITY;
        }
        double s = 0;
        corr.assign(NM, 0.0);
        for (int q = 0; q < NM; q++) { double pc = K * exp(lp[dummyOf[q]]); corr[q] = pc < 1.0 ? log1p(-pc) : -INFINITY; }
        for (int p = 0; p < NP; p++) if (isReal[p]) s += w[p] * (lp[p] - (variable ? corr[maskOf[p]] : 0.0));
        return isfinite(s) ? s : -1e300;
    }
    // log-likelihood for branch lengths len and gamma shape alpha; force: recompute every branch (check, start)
    double eval(const vector<double> &len, double alpha, bool force = false) {
        bool ar = force || !init || alpha != alphaC;
        if (ar) rcP = discreteGamma(alpha, C); else rcP = rc;
        dl.clear(); bool any = false;
        for (int b : post) { bool d = ar || len[b] != lenC[b]; if (forceB[b]) { d = true; forceB[b] = 0; } for (int k : kids[b]) if (dirty[k]) d = true; dirty[b] = d; if (d) { dl.push_back(b); any = true; } }
        alphaP = alpha; for (int b : dl) lenP[b] = len[b];
        if (!any) { pend = false; return lnC; }
        for (int b : dl) branchMsg(b, len[b], rcP, 1 - act[b]);
        lnP = rootLL(); pend = true;
        if (!init) commit();
        return lnP;
    }
    void commit() {
        if (!pend) return;
        for (int b : dl) { act[b] ^= 1; dirty[b] = 0; lenC[b] = lenP[b]; }
        alphaC = alphaP; rc = rcP; lnC = lnP; pend = false; init = true; dl.clear();
    }
    void clearPending() { for (int b : dl) dirty[b] = 0; dl.clear(); pend = false; }
};

class Chain {
public:
    int n = 0, mF = 0, N = 0, nNodes = 0, root = -1;
    bool useOrigin = false; string cond, mode; bool hasClock = true, useData = true;
    double rho = 1.0, lnRho = 0.0; RootPrior rootPrior; RootPrior originPrior;
    double origin = 0.0; // origin age (origin mode); unused in root mode

    // tree arrays
    vector<int> par, c0, c1; vector<double> age; vector<char> sa; vector<string> names;
    vector<double> winMin, winMax; double lnWin = 0.0;

    // extant bookkeeping
    vector<char> isExtInt; vector<int> extNode; vector<string> extName; // extant internal nodes
    double uclnMu = 0; int K = 0, J = 0;                                                   // branches, terms
    vector<int> bpar, bch; vector<vector<int>> tb; vector<double> obs, se, lnSe, seL; vector<array<int, 4>> nodeTerms; vector<int> nNodeTerms;
    vector<array<int, 3>> nodeBranches; vector<int> nNodeBranches;
    vector<double> tll; vector<int> bTerm;
    // ---- tip dating (input sections tip_dating, placed, dna_tips, morph_*; see TIP_DATING.md). tipOn = false: none of this is used.
    // placed[f]: fossil f is a tip of a data block, fixed where the combined analysis put it (it may still be a sampled ancestor);
    // the regraft moves move only the other fossils (freeF). dnaTip[v]: tip v belongs to the DNA block (living species, fossils with
    // ancient DNA). Morphology block: KM branches (mbpar, mbch: node at each end; a tip may be a fossil), JM terms (unrooted edges)
    // with measured length mobs and bootstrap error mse; expected length = sum over the branches of the term of rate x time.
    // Morphological clock mclk: 0 strict (one rate mM), 1 ln (uncorrelated lognormal, mean mM, sd of log rate mS), 2 igr
    // (independent gamma rates, shape t/v, rate t/(v mM), v = mS). mM ~ Exp(mRateP); mS ~ Exp(mHypP).
    bool tipOn = false; vector<char> placed, dnaTip, mNode; vector<int> freeF; vector<vector<uint32_t>> mkRows; vector<int> mkBranch; int mkL = 0;
    int KM = 0, JM = 0, LM = 0, mclk = 0, nLeftSe = 0; vector<int> mbpar, mbch; vector<vector<int>> mtb; vector<double> mobs, mse, mlnSe, mseL, mRates; vector<vector<double>> mpX, mpY;   // morph_profile: exact log-likelihood of a morphology edge on a grid of lengths
    double mM = 0.1, mS = 0.3, mRateP = 1.0, mHypP = 3.0, lnMorph = 0.0, lnMorphP = 0.0;
    Tune tMRate, tMMean, tMSigma, tMJoint, tMSigR;
    // exact morphology likelihood (section morph_mk): mk replaces the morph_terms; mA = gamma shape of the rates across characters ~ Exp(1)
    mutable MkLik mk; double mA = 1.0; Tune tMAlpha;
    // morph_free (TIP_DATING.md): fossils with characters are not placed; they move (regraft) like other free fossils, within their
    // constraints. The morphology tree is the full tree reduced to the taxa with characters (mTip), rebuilt after each move of such a
    // fossil: branch v runs from node v up to its nearest kept ancestor mbpar[v] (-1: v is not a branch). KM = number of nodes.
    bool mFree = false; vector<char> mTip, mKeep, mHas; vector<int> mOrd, mStk, mAnc; vector<vector<int>> mNk; int nMTip = 0;
    void rebuildMorphTree(bool clearForce = false);
    double meanMRate() const { if (mFree) { double t = 0; for (int b : mk.post) t += mRates[b]; return mk.post.empty() ? 0.0 : t / mk.post.size(); } return KM ? accumulate(mRates.begin(), mRates.end(), 0.0) / KM : 0.0; }
    // --morph-time (TIP_DATING.md): the morphological rate of every branch is multiplied by g(u), u = age / root age (1 at the root, 0 today),
    // g = 1 today: trend g = exp(mTk u); shift g = exp(mTk) for u > mTx, 1 after it. mTk ~ Normal(0, sd mTsd), mTx ~ Uniform(0, 1). The length of
    // a branch is its clock rate x the integral of g over the branch (mbEff), so mM is the mean rate at the present.
    int mT = 0; double mTk = 0.0, mTx = 0.5, mTsd = 1.5; Tune tMT[4]; int lastMT = 0; bool moveMorphTime();
    inline double mbEff(int i) const {
        if (mT == 0) return mbTime(i);
        if (mbpar[i] < 0) return 0.0; double T = age[root], pa = age[mbpar[i]], ca = mbch[i] < 0 ? 0.0 : age[mbch[i]]; if (ca > pa) swap(pa, ca);
        if (mT == 1) { double k = mTk, d = k * (pa - ca) / T; return exp(k * ca / T) * (fabs(d) < 1e-12 ? pa - ca : (pa - ca) * expm1(d) / d); }
        return (pa - ca) + expm1(mTk) * max(0.0, pa - max(ca, mTx * T));
    }
    double mkLL(const vector<double> &rs, double mm, double alpha, bool force = false) const {
        vector<double> &len = mk.lenS; len.resize(KM); for (int b = 0; b < KM; b++) len[b] = (mclk == 0 ? mm : rs[b]) * mbEff(b);
        return mk.eval(len, alpha, force);
    }
    inline double mbTime(int i) const { if (mbpar[i] < 0) return 0.0; double pa = age[mbpar[i]], ca = mbch[i] < 0 ? 0.0 : age[mbch[i]]; return fabs(pa - ca); }
    inline double mRate(int i) const { return mclk == 0 ? mM : mRates[i]; }
    double morphLLGiven(const vector<double> &rs, double mm) const {
        double s = 0; if (!useData) return 0.0;
        if (mk.on) return mkLL(rs, mm, mA);
        for (int j = 0; j < JM; j++) { double e = 0; for (int b : mtb[j]) e += (mclk == 0 ? mm : rs[b]) * mbEff(b); e = fabs(e);
            if (!mpX.empty() && !mpX[j].empty()) s += profLL(j, e);
            else s += -0.5 * LN2PI - mlnSe[j] - 0.5 * sq((mobs[j] - e) / (e < mobs[j] ? mseL[j] : mse[j])); }
        return s;
    }
    // piecewise-linear log-likelihood between grid points; beyond the last point, the slope of the last segment
    double profLL(int j, double e) const {
        const vector<double> &X = mpX[j], &Y = mpY[j]; int n = (int)X.size();
        if (e <= X[0]) return Y[0];
        int k = (int)(upper_bound(X.begin(), X.end(), e) - X.begin());
        if (k >= n) k = n - 1;
        return Y[k - 1] + (Y[k] - Y[k - 1]) * (e - X[k - 1]) / (X[k] - X[k - 1]);
    }
    double morphPriorGiven(const vector<double> &rs, double mm, double ss) const {
        double s = log(mRateP) - mRateP * mm;
        if (mk.on) s -= mA;   // gamma shape ~ Exp(1)
        if (mT) s += -0.5 * LN2PI - log(mTsd) - 0.5 * sq(mTk / mTsd);   // the shift time is uniform: no term
        if (mclk == 0) return s;
        s += log(mHypP) - mHypP * ss;
        if (mclk == 1) { double mu_ = log(mm) - 0.5 * ss * ss; for (int b = 0; b < KM; b++) s += lnLognorm(rs[b], mu_, ss); }
        else for (int b = 0; b < KM; b++) { double t = (mbpar[b] < 0 ? 1.0 : mbTime(b)) + 0.01; s += lnGamma(rs[b], t / ss, t / (ss * mm)); }   // morph_free: a node that is not a branch, t = 1
        return s;
    }
    // morph_free: a node that is not a branch of the morphology tree (mbpar < 0) keeps a rate that no likelihood term uses (an
    // auxiliary variable, so that a fossil move can make the node a branch). Its prior term stays in morphPriorGiven, so these rates
    // must be drawn from that prior: drawAux (Gibbs, morph_aux_rates) and, in the moves of the clock mean and variance, redrawn with
    // the proposal, their terms cancelling (auxPrior). Kept fixed, they would sit at the mean and drive the variance to 0.
    double auxPrior(const vector<double> &rs, double mm, double ss) const {
        if (!mFree || mclk == 0) return 0.0; double s = 0, mu_ = log(mm) - 0.5 * ss * ss;
        for (int b = 0; b < KM; b++) if (mbpar[b] < 0) s += mclk == 1 ? lnLognorm(rs[b], mu_, ss) : lnGamma(rs[b], 1.01 / ss, 1.01 / (ss * mm));
        return s;
    }
    void drawAux(vector<double> &rs, double mm, double ss) {
        if (!mFree || mclk == 0) return; double mu_ = log(mm) - 0.5 * ss * ss;
        for (int b = 0; b < KM; b++) if (mbpar[b] < 0) {
            double r;
            do { if (mclk == 1) r = exp(mu_ + ss * rng.normal());
                 else { double a = 1.01 / ss, g = a >= 1 ? rng.gamma1(a) : rng.gamma1(a + 1.0) * pow(rng.u(), 1.0 / a); r = g * ss * mm / 1.01; }
            } while (!rateIn(r));
            rs[b] = r;
        }
    }
    // change of the morphology terms (times the data power) and of the morphological clock prior after ages changed; commitMorph keeps them
    double nMorph = 0, nMorphP = 0;
    double dMorph() { double d = 0; if (tipOn) { nMorph = morphLLGiven(mRates, mM); nMorphP = morphPriorGiven(mRates, mM, mS); d = beta * (nMorph - lnMorph) + (nMorphP - lnMorphP); }
        if (pc) { nPc = pcLL(); nPcP = pcPrior(m); d += beta * (nPc - lnPc) + (nPcP - lnPcP); } return d; }
    void commitMorph() { if (tipOn) { lnMorph = nMorph; lnMorphP = nMorphP; mk.commit(); } if (pc) { lnPc = nPc; lnPcP = nPcP; } }
    // DNA rate per piece (tip dating, default with --clock exp; TIP_DATING.md), as RevBayes: pr[v] = DNA rate of the branch above node v of the full tree, ~ Exp(mean m), every node
    // (the root's rate is used by nothing; it keeps the number of rates fixed when a fossil moves above the root). DNA branch b runs from
    // its lower node (bch, or pcTip for a living tip) up to bpar through the attachment nodes of fossils; length = sum of pr x time.
    // The DNA terms move from the usual machinery (J = 0, no clock moves) to pcLL; they enter every move through dMorph / commitMorph.
    bool pc = false; int Jp = 0; vector<int> pcTip; vector<double> pr; double lnPc = 0, lnPcP = 0, nPc = 0, nPcP = 0; Tune tPR, tPM, tPJ;
    double pcLen(int b) const { int v = bch[b] >= 0 ? bch[b] : pcTip[b], t = bpar[b]; double x = 0; while (v != t) { int p = par[v]; if (p < 0) { fprintf(stderr, "--dna-pieces: DNA branch no longer a path\n"); exit(1); } x += pr[v] * (age[p] - age[v]); v = p; } return x; }
    double pcLL() const { if (!useData) return 0.0; double x = 0; for (int j = 0; j < Jp; j++) { double e = 0; for (int b : tb[j]) e += pcLen(b); e = fabs(e);
        x += dLL(j, e); } return x; }
    double pcPrior(double mm) const { double x = log(10.0) - 10.0 * mm; for (double r : pr) x += -log(mm) - r / mm; return x; }
    bool movePcRate(); bool movePcMean(); bool movePcJoint();
    // tip dating: full recomputation of the DNA terms and DNA rate prior (moves that change the time of a branch ending at a fossil tip)
    vector<double> nvAll; double nRP = 0;
    double dDNAFull() { double d = 0; nvAll.resize(J); for (int j = 0; j < J; j++) { nvAll[j] = useData ? termLL(j) : 0.0; d += nvAll[j] - tll[j]; } nRP = hasClock ? rateLnPrior() : 0.0; return beta * d + (nRP - lnRatePrior); }
    void commitDNAFull() { double d = 0; for (int j = 0; j < J; j++) { d += nvAll[j] - tll[j]; tll[j] = nvAll[j]; } lnData += d; lnRatePrior = nRP; }
    bool moveMorphRate(); bool moveMorphMean(); bool moveMorphSigma(); bool moveMorphJoint(); bool moveMorphAlpha(); bool moveMorphAux(); bool moveMorphSigmaRates();

    // constraints
    int nCons = 0; vector<vector<int>> consMembers; vector<int> parentCons; vector<int> x; vector<int> homeC; vector<vector<int>> region; vector<int> label, pos;
    vector<string> consName;
    // crown option: crownOf[f] = extant node v; fossil f may attach only below v (inside the crown), never on or above v's stem. -1 = no crown rule
    // stem option: stemOf[f] = extant node v; fossil f may not attach below v (outside the crown); its clade constraint keeps it in the total group
    // daughter-stem option: dsOf[f] = extant node v; fossil f is inside the crown of v (crownOf[f] = v) but in neither daughter crown:
    // dsA[f], dsB[f] are the two extant nodes next below v (an extant internal node or a single living species), so f sits on the stem
    // of one of them (or on an edge of a fossil side branch hanging from those stems). -1 = no daughter-stem rule
    vector<int> crownOf, stemOf, dsOf, dsA, dsB; int nCrown = 0, nStem = 0, nDS = 0;
    inline bool belowNode(int c, int v) const { for (int u = par[c]; u != -1; u = par[u]) if (u == v) return true; return false; } // v is a proper ancestor of c
    inline bool inCrown(int f) const { return (crownOf[f] < 0 || belowNode(f, crownOf[f])) && (stemOf[f] < 0 || !belowNode(f, stemOf[f]))
                                              && (dsOf[f] < 0 || (!belowNode(f, dsA[f]) && !belowNode(f, dsB[f]))); }

    // parameters
    double m = 0; vector<double> rates; double sumRates = 0;
    // FBD rates: lamV[i], muV[i], psiV[i] for interval i (0 = youngest); nShift = 0 is the constant-rate model.
    // vary[w] (w = 0 lambda, 1 mu, 2 psi): false = one value shared by all intervals (all entries equal, one free parameter).
    int nShift = 0, nInt = 1; vector<double> shiftT; bool vary[3] = {true, true, true};
    vector<double> lamV{0.0}, muV{0.0}, psiV{0.0}; int lastInt = 0;
    // shift times: shLo[k] <= T_k <= shHi[k] (a fixed time has shLo = shHi). estMode 0: all fixed; 1: each estimated time uniform on its own
    // window (windows disjoint and increasing); 2: K ordered times uniform on one common window (density K!/W^K). lnShiftPrior is that density.
    int estMode = 0, nEst = 0, lastShift = 0; bool lastShiftSlide = false; vector<double> shLo, shHi; vector<int> estIdx; double lnShiftPrior = 0.0; vector<Tune> tSh;
    double betaF = 1.0; // power on the FBD density (stepping-stone with --ss-power fbd); 1 otherwise
    void parseShifts(const string &spec, const vector<double> &inputT);
    // ---- diffusion of lambda and/or mu through time (--rate-diffusion). diffW[w] (w = 0 lambda, 1 mu): the interval values of rate w
    // are a geometric Brownian motion sampled at the interval midpoints, running from the oldest interval (index nInt-1) to the youngest (0):
    //   V[nInt-1] ~ Exp(10);   ln V[i] ~ Normal(ln V[i+1] + alpha_w dt_i, sigma_w^2 dt_i),  i = nInt-2 .. 0,
    // dt_i = time between the midpoints of intervals i+1 and i (the oldest interval has no upper end and is placed at its lower end).
    // sigma_w ~ Exp(diffSigRate) (diffusion, per sqrt(Myr)); alpha_w ~ Normal(0, diffDriftSd) (drift, per Myr; alpha > 0: the rate rises
    // towards the present); diffDriftSd = 0 fixes alpha at 0. Defaults scale with the span S of the grid (the oldest shift time):
    // diffSigRate = sqrt(S) and diffDriftSd = 1/S, so that diffusion and drift are each expected to change a rate by about one
    // log unit (a factor of e) over the whole grid, whatever the age of the clade. psi keeps its independent Exp(10) values. All lineages alive at one time
    // share the rates: this is not the lineage-specific model of Quintero et al. (2025), which has no closed-form density.
    bool diffOn = false, diffW[2] = {false, false}; double dSig[2] = {0.1, 0.1}, dAlp[2] = {0.0, 0.0}, diffSigRate = 10.0, diffDriftSd = 0.01;
    bool diffFixSig = false;   // --diffusion-sigma X: sigma is fixed at X for both rates (not estimated)
    vector<double> diffDt; Tune tDiff[10]; int lastDiff = 0; // tunings: sigma_lambda, sigma_mu, alpha_lambda, alpha_mu, path scale lambda, path scale mu; 6-9: sigma and alpha again, for the moves that keep the standardized steps
    double lnDiffPath(const vector<double> &V, double sg, double al) const {
        double s = log(10.0) - 10.0 * V[nInt - 1];
        for (int i = nInt - 2; i >= 0; i--) { double sd = sg * sqrt(diffDt[i]), z = (log(V[i]) - log(V[i + 1]) - al * diffDt[i]) / sd; s += -log(V[i]) - log(sd) - 0.5 * LN2PI - 0.5 * z * z; }
        return s;
    }
    double lnDiffHyper(int w) const { double s = diffFixSig ? 0.0 : log(diffSigRate) - diffSigRate * dSig[w]; if (diffDriftSd > 0) s += -0.5 * LN2PI - log(diffDriftSd) - 0.5 * sq(dAlp[w] / diffDriftSd); return s; }
    inline int nFree(int w) const { return vary[w] ? nInt : 1; }
    inline int nUD() const { return (vary[0] || vary[1]) ? nInt : 1; }
    vector<double> &rateVec(int w) { return w == 0 ? lamV : w == 1 ? muV : psiV; }
    const vector<double> &rateVec(int w) const { return w == 0 ? lamV : w == 1 ? muV : psiV; }
    bool ucln = false; double sigma = 0.5; vector<double> calLo, calHi; // UCLN clock and uniform calibrations on extant node ages
    int clk = 0; double hyperRate = 3.0; bool timeDep = false;          // clock model (see lnRateTerm); timeDep: igr, acln (prior depends on branch time)
    vector<int> pb; vector<array<int, 2>> chB; vector<int> nCh;          // parent branch and child branches of each branch (extant tree)
    double beta = 1.0;                                                   // power on the data term (stepping-stone / path sampling)
    SkyFBD P, Pn; // current FBD quantities and a scratch copy for rate proposals

    // cached log densities
    double lnFBD = 0, lnRoot = 0, lnHyper = 0, lnRatePrior = 0, lnData = 0;
    double lnCalConst = 0.0; vector<double> initRates;
    long iter = 0; long burnDone = 0; RNG rng;
    Tune tLam, tMu, tPsi, tUD, tRootS, tRootCo, tOrigin, tRate, tMean, tJoint, tVec, tSigma;
    Tune tTS, tCS;               // tunings of the time-scale moves (--timescale-move): whole tree, one clade
    Tune tPair;                  // tuning of node_pair_coupled (log scale factor)
    vector<int> brAbove;         // extant branch whose child end is node v (-1: none), for timescale_clade
    vector<Tune> tSky; // tunings of the lambda, mu, psi and up-down moves of intervals 1..nShift (index 4 * i + w); interval 0 uses tLam, tMu, tPsi, tUD
    Tune &tuneFor(int w, int i) { if (i == 0) return w == 0 ? tLam : w == 1 ? tMu : w == 2 ? tPsi : tUD; return tSky[4 * i + w]; }
    const Tune &tuneFor(int w, int i) const { if (i == 0) return w == 0 ? tLam : w == 1 ? tMu : w == 2 ? tPsi : tUD; return tSky[4 * i + w]; }
    array<long, N_MOVES> att{}, acc{};
    vector<double> weights; vector<double> cum; double totalW = 0;
    Options opt;
    bool tuning = false;

    explicit Chain(const Options &o) : rng(o.seed), opt(o) {}

    void read(const string &path);
    void init(); void setupMoves();
    double lnFBDFull(const SkyFBD &p) const; void recomputeAll();
    double lnHyperFull() const {
        if (nShift == 0) return (log(10.0) - 10.0 * lamV[0]) + (log(10.0) - 10.0 * muV[0]) + (log(10.0) - 10.0 * psiV[0]);
        double s = 0;
        for (int w = 0; w < 3; w++) {
            if (diffOn && w < 2 && diffW[w]) { s += lnDiffPath(rateVec(w), dSig[w], dAlp[w]) + lnDiffHyper(w); continue; }   // diffusion through time
            for (int i = 0; i < nFree(w); i++) s += log(10.0) - 10.0 * rateVec(w)[i];   // each free rate ~ Exp(10)
        }
        return s + lnShiftPrior;   // prior density of the estimated shift times (0 when all are fixed)
    }
    inline double top(int v) const { return par[v] == -1 ? origin : age[par[v]]; }
    inline int sib(int v) const { int p = par[v]; return c0[p] == v ? c1[p] : c0[p]; }
    inline bool isSAParent(int v) const { return v >= N && ((c0[v] < N && sa[c0[v]]) || (c1[v] < N && sa[c1[v]])); }
    inline double branchTime(int i) const { double pa = age[bpar[i]], ca = bch[i] < 0 ? 0.0 : age[bch[i]]; return fabs(pa - ca); }
    double termMean(int j) const { double s = 0; for (int b : tb[j]) s += rates[b] * branchTime(b); return fabs(s); }
    inline double termLL(int j) const { return dLL(j, termMean(j)); }
    // Log-likelihood of DNA term j at length x. Normal (clade-dating default): error se fixed at the observed length (seL = se except with left_se, tip dating).
    // Poisson-shaped (tip-dating default, or --dna-terms poisson): a ln x - b x, peak at the observed length m and curvature 1/se^2 there (a = m b, b = m / se^2,
    // at least 1 / se); the error grows with the length, as with the exact likelihood, so short alignments do not pull the clock rate down.
    bool dPois = false; vector<double> pA, pB, pC;
    inline double dLL(int j, double x) const { if (dPois) { x = max(x, 1e-300); return pC[j] + (pA[j] > 0 ? pA[j] * log(x) : 0.0) - pB[j] * x; }
        return -0.5 * LN2PI - lnSe[j] - 0.5 * sq((obs[j] - x) / (x < obs[j] ? seL[j] : se[j])); }
    // ---- clock models. clk: 0 exp (rate ~ Exp(mean m)), 1 ln (uncorrelated lognormal, mean m, sd of log rate = sigma),
    // 2 gam (rate ~ Gamma(shape k, rate k/m), k = sigma), 3 igr (independent gamma rates, MrBayes: shape t/v, rate t/(v m), v = sigma),
    // 4 acln (autocorrelated lognormal: log r ~ N(log r_parent - s^2 t/2, s^2 t), s = sigma; branches at the root use m as parent rate).
    // igr and acln use t = branch time + 0.01 Myr. m ~ Exp(10); hyperparameter sigma ~ Exp(hyperRate).
    static double lnLognorm(double r, double mu_, double sd) { double z = (log(r) - mu_) / sd; return -log(r) - log(sd) - 0.5 * LN2PI - 0.5 * z * z; }
    static double lnGamma(double r, double a, double b) { return a * log(b) - lgamma(a) + (a - 1.0) * log(r) - b * r; }
    inline double lnRateTerm(int b, double r, double pr, double mm, double ss) const {
        switch (clk) {
            case 0: return log(1.0 / mm) - r / mm;
            case 1: return lnLognorm(r, log(mm) - 0.5 * ss * ss, ss);
            case 2: return lnGamma(r, ss, ss / mm);
            case 3: { double t = branchTime(b) + 0.01; return lnGamma(r, t / ss, t / (ss * mm)); }
            default: { double t = branchTime(b) + 0.01; return lnLognorm(r, log(pr) - 0.5 * ss * ss * t, ss * sqrt(t)); }
        }
    }
    inline double lnRateB(int b) const { return lnRateTerm(b, rates[b], pb[b] >= 0 ? rates[pb[b]] : m, m, sigma); }
    inline double lnRateP1(double r) const { // exp and ln only (clocks whose term needs no branch time or parent rate)
        if (clk == 1) { double z = (log(r) - uclnMu) / sigma; return -log(r) - log(sigma) - 0.5 * LN2PI - 0.5 * z * z; }
        return log(1.0 / m) - r / m;
    }
    double lnHyperClock(double ss) const { return clk == 0 ? 0.0 : log(hyperRate) - hyperRate * ss; }
    double rateLnPriorGiven(const vector<double> &rs, double mNew, double sNew) const {
        double s = 0;
        if (clk <= 1) { double uMu = log(mNew) - 0.5 * sNew * sNew; for (double r : rs) { if (clk == 1) { double z = (log(r) - uMu) / sNew; s += -log(r) - log(sNew) - 0.5 * LN2PI - 0.5 * z * z; } else s += log(1.0 / mNew) - r / mNew; } }
        else for (int b = 0; b < K; b++) s += lnRateTerm(b, rs[b], pb[b] >= 0 ? rs[pb[b]] : mNew, mNew, sNew);
        s += log(10.0) - 10.0 * mNew; s += lnHyperClock(sNew); return s;
    }
    double rateLnPrior() const { return rateLnPriorGiven(rates, m, sigma); }
    // branches whose prior term changes when the rates of branches bs change (themselves, plus their child branches under acln)
    int rateSet(const int *bs, int nb, array<int, 12> &out) const {
        int k = 0;
        auto add = [&](int b) { for (int i = 0; i < k; i++) if (out[i] == b) return; out[k++] = b; };
        for (int i = 0; i < nb; i++) { add(bs[i]); if (clk == 4) for (int q = 0; q < nCh[bs[i]]; q++) add(chB[bs[i]][q]); }
        return k;
    }
    double localRateP(const array<int, 12> &s, int k) const { double x = 0; for (int i = 0; i < k; i++) x += lnRateB(s[i]); return x; }
    array<int, 12> nodeBranches12(int v) const { array<int, 12> a{}; for (int i = 0; i < nNodeBranches[v]; i++) a[i] = nodeBranches[v][i]; return a; }
    void setLabel(int v, int L);
    void prune(int p, int s, int g); void attach(int p, int f, int c, double a);
    int pickRegion(int C, int p, int f);
    bool eligible(int x, int C, int p, int f) const;
    int neighbors(int c, int C, int p, int f, array<int, 4> &out) const;

    // moves
    bool moveNode(); bool moveCoupled(); bool movePair(); bool moveFossilAge(); bool moveRegraft(bool local); bool moveCollapseExpand();
    bool moveRoot(bool coupled); bool moveOrigin(); bool moveRate(); bool moveJoint(); bool moveVector(); bool moveMean(); bool moveSigma();
    bool moveFBDScale(int which); bool moveUpDown(); bool moveShift(); bool moveShiftData(); bool moveRelocate(); bool moveUnit(); bool moveFossilClade(); int fossilCladeList(vector<int> &out) const; bool moveDiffHyper(); bool moveDiffPath();
    bool moveTimeScale(); bool moveCladeScale(); bool scaleAges(int top_, double c, vector<pair<int, double>> &saved);
    vector<int> unitCons; vector<vector<int>> unitFossils;   // constraints with fossils only (moved as one clade by regraft_clade), and their fossils
    // data-guided shift proposals (moves shift_data, shift_relocate): exposure (lineage time) and fossil counts of the sampled tree
    vector<double> exA, exC, exN, foA; void buildExposure();
    vector<pair<double, double>> evBuf; vector<double> evW; vector<char> evHas;   // work space of buildExposure
    mutable vector<double> lgTab; mutable double lgBeta = NAN;                     // lgamma(betaF k + 1), k = 0..fossils, for the current betaF
    double lgN(int k) const { if (!(lgBeta == betaF)) { lgTab.resize(N - n + 1); for (int i = 0; i <= N - n; i++) lgTab[i] = lgamma(betaF * i + 1.0); lgBeta = betaF; } return lgTab[k]; }
    double expo(double t) const; int fosBelow(double t) const;
    double scoreInt(double a, double b) const;           // ln of the Poisson-Gamma approximation to the psi part of one interval [a, b)
    double scoreCnt(int k, double L) const { return lgN(k) - (betaF * k + 1.0) * log(betaF * L + 10.0); }   // scoreInt from the counts
    double lnQpsi(double a, double b, double p) const;  // ln density of the psi proposal Gamma(beta n + 1, beta L + 10) of interval [a, b)
    double drawPsi(double a, double b);
    bool redrawPsi() const { return vary[2] && weights[M_PSI] > 0; }
    double lnSegQ(const vector<double> &bp, const vector<double> &ew, double lwSum, double t, double lo, double hi) const;
    double drawSeg(const vector<double> &bp, const vector<double> &ew, double lwSum, double lo, double hi);
    void validate();

    // output
    void run(); void runSS(); bool step(int mv); int pickMove(); void tuneHit(int mv, bool ok); void writeHeader(FILE *lf, FILE *tf); void writeLog(FILE *lf); void writeTree(FILE *tf);
    string newick() const; void saveCheckpoint(const string &p) const; void loadCheckpoint(const string &p);
    void dumpState(FILE *f);
    void summary() const;
};

// ------------------------------------------------------------------------------------------------
static void die(const string &m) { cerr << "ERROR: " << m << endl; exit(2); }

void Chain::read(const string &path) {
    ifstream in(path); if (!in) die("cannot open input " + path);
    string tok; int fmt; in >> tok >> fmt; if (tok != "FFBD") die("not a ffbd input file");
    map<string, string> kv;
    string key;
    // scalar header up to the "tips" keyword
    string rootp, origp; vector<double> rootv, origv;
    double initCond = 0, initClock = 0; vector<double> initLam{0.0}, initMu{0.0}, initPsi{0.0};
    auto restNums = [&](const string &k) { string line; getline(in, line); istringstream ls(line); vector<double> v; double d; while (ls >> d) v.push_back(d); if (v.empty()) die("no value after " + k); return v; };
    string shiftRatesIn = "", shiftSpecIn = "", diffIn = "", diffPriorIn = "";
    while (in >> key) {
        if (key == "tips") break;
        if (key == "cond") in >> cond;
        else if (key == "mode") { in >> mode; }
        else if (key == "n") in >> n;
        else if (key == "m") in >> mF;
        else if (key == "rho") in >> rho;
        else if (key == "root_prior") { in >> rootp; int c = rootp == "normal" ? 2 : rootp == "uniform" ? 2 : rootp == "soft" ? 4 : rootp == "offsetexp" ? 2 : rootp == "offsetlognormal" ? 3 : rootp == "beta" ? 4 : 0; rootv.resize(c); for (auto &v : rootv) in >> v; }
        else if (key == "origin_prior") { in >> origp; int c = origp == "uniform" ? 2 : 0; origv.resize(c); for (auto &v : origv) in >> v; }
        else if (key == "init_lambda") initLam = restNums(key);   // one value (all intervals) or one per interval
        else if (key == "init_mu") initMu = restNums(key);
        else if (key == "init_psi") initPsi = restNums(key);
        else if (key == "rate_shifts") getline(in, shiftSpecIn);
        else if (key == "shift_rates") in >> shiftRatesIn;
        else if (key == "rate_diffusion") in >> diffIn;
        else if (key == "diffusion_prior") in >> diffPriorIn;      // R,S: sigma ~ Exp(R), alpha ~ Normal(0, S)
        else if (key == "init_cond_age") in >> initCond;
        else if (key == "init_clock") in >> initClock;
        else if (key == "rate_prior") { string rp; in >> rp; ucln = (rp == "ucln"); }
        else if (key == "init_sigma") in >> sigma;
        else die("unknown header key " + key);
    }
    useOrigin = (cond == "origin");
    if (rootp == "normal") { rootPrior.type = 1; rootPrior.a = rootv[0]; rootPrior.sd = rootv[1]; }
    else if (rootp == "uniform") { rootPrior.type = 2; rootPrior.a = rootv[0]; rootPrior.b = rootv[1]; }
    else if (rootp == "offsetexp") { rootPrior.type = 4; rootPrior.a = rootv[0]; rootPrior.b = rootv[1]; if (!(rootPrior.b > rootPrior.a)) die("root_prior offsetexp MIN MEAN: MEAN must exceed MIN"); }
    else if (rootp == "offsetlognormal") { rootPrior.type = 5; rootPrior.a = rootv[0]; rootPrior.b = rootv[1]; rootPrior.sd = rootv[2]; if (!(rootPrior.sd > 0)) die("root_prior offsetlognormal MIN MU SIGMA: SIGMA must be positive"); }
    else if (rootp == "beta") { rootPrior.type = 6; rootPrior.a = rootv[0]; rootPrior.b = rootv[1]; rootPrior.ba = rootv[2]; rootPrior.bb = rootv[3]; if (!(rootPrior.b > rootPrior.a && rootPrior.ba > 0 && rootPrior.bb > 0)) die("root_prior beta MIN MAX A B: MAX must exceed MIN, A and B must be positive"); }
    else if (rootp == "soft") { rootPrior.type = 3; rootPrior.a = rootv[0]; rootPrior.b = rootv[1]; rootPrior.sd = rootv[2]; rootPrior.p = rootv[3]; }
    if (origp == "uniform") { originPrior.type = 2; originPrior.a = origv[0]; originPrior.b = origv[1]; }
    N = n + mF; nNodes = 2 * N - 1;
    int cnt; in >> cnt; if (cnt != N) die("tips count");
    names.resize(N); winMin.resize(N); winMax.resize(N);
    for (int i = 0; i < N; i++) { int id; string nm; string typ; double mn, mx; in >> id >> nm >> typ >> mn >> mx; if (id != i) die("tip order"); names[i] = nm; winMin[i] = mn; winMax[i] = mx; }
    in >> key >> cnt; if (key != "initial_tree" || cnt != nNodes) die("initial_tree section " + key);
    par.assign(nNodes, -1); c0.assign(nNodes, -1); c1.assign(nNodes, -1); age.assign(nNodes, 0.0); sa.assign(nNodes, 0);
    for (int i = 0; i < nNodes; i++) { int id, p, a, b; double t; int s; in >> id >> p >> a >> b >> t >> s; par[id] = p; c0[id] = a; c1[id] = b; age[id] = t; sa[id] = (char)s; if (p == -1) root = id; }
    in >> key >> nCons; if (key != "constraints") die("constraints section");
    // constraint 0 is the pseudo-constraint "whole tree"
    consMembers.assign(nCons + 1, {}); consName.assign(nCons + 1, "ROOT"); consMembers[0].resize(N); iota(consMembers[0].begin(), consMembers[0].end(), 0);
    for (int k = 1; k <= nCons; k++) { int nm; string name; in >> name >> nm; consName[k] = name; consMembers[k].resize(nm); for (auto &v : consMembers[k]) in >> v; }
    in >> key >> cnt; if (key != "extant_nodes") die("extant_nodes section");
    extNode.resize(cnt); extName.resize(cnt);
    for (int i = 0; i < cnt; i++) { in >> extNode[i] >> extName[i]; }
    in >> key >> K; if (key != "branches") die("branches section");
    bpar.resize(K); bch.resize(K);
    for (int i = 0; i < K; i++) { int id, a, b; in >> id >> a >> b; bpar[id] = a; bch[id] = b; }
    in >> key >> J; if (key != "terms") die("terms section");
    tb.resize(J); obs.resize(J); se.resize(J); lnSe.resize(J);
    for (int j = 0; j < J; j++) { int id, nb; double o, s; in >> id >> o >> s >> nb; obs[id] = o; se[id] = s; lnSe[id] = log(s); tb[id].resize(nb); for (auto &v : tb[id]) in >> v; }
    seL = se;
    vector<double> initR;
    calLo.assign(nNodes, -1.0); calHi.assign(nNodes, -1.0); crownOf.assign(N, -1); stemOf.assign(N, -1); dsOf.assign(N, -1); dsA.assign(N, -1); dsB.assign(N, -1);
    while (in >> key) {
        if (key == "crown" || key == "stem" || key == "daughter_stem") {
            int c; in >> c;
            for (int i = 0; i < c; i++) { int f, v; in >> f >> v; if (f < n || f >= N || v < N || v >= nNodes) die(key + " entry out of range"); if (crownOf[f] >= 0 || stemOf[f] >= 0) die("fossil has two crown/stem rules");
                if (key == "stem") stemOf[f] = v; else { crownOf[f] = v; if (key == "daughter_stem") dsOf[f] = v; } }
            (key == "crown" ? nCrown : key == "stem" ? nStem : nDS) = c; continue;
        }
        if (key == "calibrations") { int c; in >> c; for (int i = 0; i < c; i++) { int v; double lo, hi; in >> v >> lo >> hi; calLo[v] = lo; calHi[v] = hi; lnCalConst -= log(hi - lo); } }
        else if (key == "init_rates") { int c; in >> c; initR.resize(c); for (auto &v : initR) in >> v; }
        // ---- tip dating (TIP_DATING.md) ----
        else if (key == "tip_dating") { int on; in >> on; tipOn = on != 0; }
        else if (key == "placed") { int c; in >> c; placed.assign(N, 0); for (int i = 0; i < c; i++) { int f; in >> f; if (f < n || f >= N) die("placed: not a fossil"); placed[f] = 1; } }
        else if (key == "dna_tips") { int c; in >> c; dnaTip.assign(N, 0); for (int i = 0; i < c; i++) { int v; in >> v; if (v < 0 || v >= N) die("dna_tips: not a tip"); dnaTip[v] = 1; } }
        else if (key == "morph_branches") { in >> KM; mbpar.resize(KM); mbch.resize(KM); for (int i = 0; i < KM; i++) { int id, a, b; in >> id >> a >> b; if (id < 0 || id >= KM) die("morph_branches: id"); mbpar[id] = a; mbch[id] = b; } }
        else if (key == "morph_terms") { in >> JM; mtb.resize(JM); mobs.resize(JM); mse.resize(JM); mlnSe.resize(JM); mseL.assign(JM, 0.0);
            for (int j = 0; j < JM; j++) { int id, nb; double o, sd; in >> id >> o >> sd >> nb; if (id < 0 || id >= JM || !(sd > 0)) die("morph_terms: id or error"); mobs[id] = o; mse[id] = sd; mseL[id] = sd; mlnSe[id] = log(sd); mtb[id].resize(nb); for (auto &v : mtb[id]) { in >> v; if (v < 0 || v >= KM) die("morph_terms: branch"); } } }
        // left_se / morph_left_se: split Normal, error below the observed length (calibrated by the likelihood at length 0, TIP_DATING.md)
        else if (key == "left_se" || key == "morph_left_se") { int c; in >> c; bool m = key[0] == 'm'; nLeftSe += c;
            for (int i = 0; i < c; i++) { int id; double sl; in >> id >> sl; if (id < 0 || id >= (m ? JM : J) || !(sl > 0)) die(key + ": id or error");
                if (m) { mseL[id] = sl; mlnSe[id] = log(0.5 * (sl + mse[id])); } else { seL[id] = sl; lnSe[id] = log(0.5 * (sl + se[id])); } } }
        else if (key == "morph_profile") { int c; in >> c; mpX.assign(JM, {}); mpY.assign(JM, {});
            for (int i = 0; i < c; i++) { int id, np; in >> id >> np; if (id < 0 || id >= JM || np < 2) die("morph_profile: id or points"); mpX[id].resize(np); mpY[id].resize(np);
                for (int q = 0; q < np; q++) { in >> mpX[id][q] >> mpY[id][q]; if (q > 0 && !(mpX[id][q] > mpX[id][q - 1])) die("morph_profile: lengths must increase"); }
                if (mpX[id][0] != 0.0) die("morph_profile: the first length must be 0"); } }
        // morph_mk K C coding NL L, then NL lines "branch characters": exact Mk likelihood (states 0-9 A-Z, ? and - missing, (01) or {01} ambiguous)
        else if (key == "morph_mk") { string cod; int nl, L; in >> mk.K >> mk.C >> cod >> nl >> L; mk.on = true;
            if (mk.K < 2 || mk.K > 32 || mk.C < 1 || (cod != "variable" && cod != "all") || L < 1) die("morph_mk: K C variable|all NL L"); mk.variable = cod == "variable";
            mkRows.assign(nl, {}); mkBranch.assign(nl, -1); uint32_t all = mk.K >= 32 ? 0xffffffffu : ((1u << mk.K) - 1);
            for (int r = 0; r < nl; r++) { string str; in >> mkBranch[r] >> str; vector<uint32_t> row; size_t i = 0;
                auto st = [&](char c) -> int { int v = isdigit((unsigned char)c) ? c - '0' : (c >= 'A' && c <= 'Z') ? c - 'A' + 10 : -1; if (v < 0 || v >= mk.K) die(string("morph_mk: state ") + c); return v; };
                while (i < str.size()) { char c = str[i];
                    if (c == '?' || c == '-') { row.push_back(all); i++; }
                    else if (c == '(' || c == '{') { uint32_t m = 0; i++; while (i < str.size() && str[i] != ')' && str[i] != '}') { m |= 1u << st(str[i]); i++; } i++; row.push_back(m); }
                    else { row.push_back(1u << st(c)); i++; } }
                if ((int)row.size() != L) die("morph_mk: row of branch " + to_string(mkBranch[r]) + " has " + to_string(row.size()) + " characters, not " + to_string(L));
                mkRows[r] = row; } mkL = L; }
        else if (key == "dna_tip_of") { int k; in >> k; pcTip.assign(K, -1); for (int i = 0; i < k; i++) { int b, t; in >> b >> t; if (b < 0 || b >= K) die("dna_tip_of: branch"); pcTip[b] = t; } }
        else if (key == "morph_free") { int on; in >> on; mFree = on != 0; }   // fossils with characters move (rows of morph_mk are tip ids)
        else if (key == "morph_sites") in >> LM;
        else if (key == "init_morph_rate") in >> mM;
        else die("unknown section after terms: " + key);
    }
    initRates = initR;
    // rate shifts: command line overrides the input. A numeric input line also gives start values for estimated times.
    vector<double> inputT;
    { string t = shiftSpecIn; replace(t.begin(), t.end(), ',', ' '); istringstream ls(t); string tk;
      while (ls >> tk) { char *e = nullptr; double d = strtod(tk.c_str(), &e); if (e && *e == 0) inputT.push_back(d); else { inputT.clear(); break; } } }
    parseShifts(opt.rateShifts.empty() ? shiftSpecIn : opt.rateShifts == "none" ? string("") : opt.rateShifts, inputT);
    if (!opt.shiftRates.empty()) shiftRatesIn = opt.shiftRates;
    nShift = (int)shiftT.size(); nInt = nShift + 1;
    if (!shiftRatesIn.empty()) {
        vary[0] = vary[1] = vary[2] = false; string t; istringstream ss(shiftRatesIn);
        while (getline(ss, t, ',')) { if (t == "lambda") vary[0] = true; else if (t == "mu") vary[1] = true; else if (t == "psi") vary[2] = true; else if (t != "none") die("shift_rates: unknown rate " + t + " (use lambda,mu,psi)"); }
    }
    if (nShift == 0) vary[0] = vary[1] = vary[2] = true;
    if (!opt.rateDiffusion.empty()) diffIn = opt.rateDiffusion;
    if (!opt.diffusionPrior.empty()) diffPriorIn = opt.diffusionPrior;
    if (!diffIn.empty() && diffIn != "none") {
        string t; istringstream ss(diffIn);
        while (getline(ss, t, ',')) { if (t == "lambda") diffW[0] = true; else if (t == "mu") diffW[1] = true; else die("rate_diffusion: unknown rate " + t + " (use lambda,mu)"); }
        diffOn = diffW[0] || diffW[1];
        if (nShift == 0) die("--rate-diffusion needs rate shifts (for example --rate-shifts grid:8)");
        if (nEst > 0) die("--rate-diffusion needs fixed shift times (not free:K or lo:hi windows)");
        for (int w = 0; w < 2; w++) if (diffW[w] && !vary[w]) die(string("--rate-diffusion: ") + (w ? "mu" : "lambda") + " is shared by all intervals (shift_rates); it cannot diffuse");
        diffSigRate = sqrt(shiftT[nShift - 1]); diffDriftSd = 1.0 / shiftT[nShift - 1];   // defaults: about one log unit of change over the grid
        if (!diffPriorIn.empty()) { string q = diffPriorIn; replace(q.begin(), q.end(), ',', ' '); istringstream ls(q); if (!(ls >> diffSigRate >> diffDriftSd) || !(diffSigRate > 0) || diffDriftSd < 0) die("--diffusion-prior: give R,S with R > 0 (sigma ~ Exp(R)) and S >= 0 (alpha ~ Normal(0, S); 0 = no drift)"); }
        auto mid = [&](int i) { return i == nShift ? shiftT[nShift - 1] : 0.5 * ((i ? shiftT[i - 1] : 0.0) + shiftT[i]); };
        diffDt.resize(nShift); for (int i = 0; i < nShift; i++) diffDt[i] = mid(i + 1) - mid(i);
        dSig[0] = dSig[1] = min(0.1, 1.0 / diffSigRate);
        if (opt.diffusionSigma >= 0) { if (!(opt.diffusionSigma > 0)) die("--diffusion-sigma: give a value above 0"); diffFixSig = true; dSig[0] = dSig[1] = opt.diffusionSigma; }
    }
    auto fillRate = [&](vector<double> &dst, const vector<double> &src, int w, const char *nm) {
        if ((int)src.size() == 1) dst.assign(nInt, src[0]);
        else if ((int)src.size() == nInt) { dst = src; if (!vary[w]) for (double v : src) if (v != src[0]) die(string("init_") + nm + ": rate is shared across intervals but per-interval values differ"); }
        else die(string("init_") + nm + ": give one value or one per interval (" + to_string(nInt) + ")");
    };
    fillRate(lamV, initLam, 0, "lambda"); fillRate(muV, initMu, 1, "mu"); fillRate(psiV, initPsi, 2, "psi");
    P.K = Pn.K = nShift; P.T = Pn.T = shiftT;
    tSh.assign(nShift, Tune()); for (int k = 0; k < nShift; k++) tSh[k].val = shHi[k] > shLo[k] ? 0.1 * (shHi[k] - shLo[k]) : 0.0;
    if (opt.noFbd) { if (nShift == 0) die("--no-fbd (test option) needs rate shifts"); P.off = Pn.off = true; }
    tSky.assign(4 * nInt, Tune());
    m = initClock; if (useOrigin) origin = initCond; else age[root] = initCond;
    if (!opt.mode.empty()) mode = opt.mode;
    hasClock = (mode == "fast"); useData = hasClock && !opt.noData;
    lnRho = log(rho);
}

void Chain::init() {
    if (!hasClock) { K = 0; J = 0; bpar.clear(); bch.clear(); tb.clear(); obs.clear(); se.clear(); lnSe.clear(); }
    // clock model: the input's rate_prior (exp or ucln) unless --clock is given
    clk = ucln ? 1 : 0;
    if (opt.clock.empty() && hasClock && !ucln) fprintf(stderr, "WARNING: no --clock given; using exp. Fit the clocks first and set the best one (README, Choosing the clock).\n");
    if (!opt.clock.empty()) {
        const char *cn[] = {"exp", "ln", "gam", "igr", "acln"}; clk = -1;
        for (int i = 0; i < 5; i++) if (opt.clock == cn[i]) clk = i;
        if (clk < 0) die("unknown --clock " + opt.clock);
        if (!ucln || clk != 1) sigma = clk == 1 ? 0.5 : clk == 2 ? 1.0 : clk == 3 ? 0.1 : 0.05;   // default start values
    }
    ucln = (clk == 1); timeDep = (clk >= 3);
    hyperRate = clk == 1 ? 3.0 : clk == 2 ? 1.0 : 10.0;
    if (opt.hyperRate > 0) hyperRate = opt.hyperRate;
    if (opt.initHyper > 0) sigma = opt.initHyper;
    pb.assign(K, -1); chB.assign(K, array<int, 2>{-1, -1}); nCh.assign(K, 0);
    for (int b = 0; b < K; b++) for (int q = 0; q < K; q++) if (bch[q] >= 0 && bch[q] == bpar[b]) { pb[b] = q; if (nCh[q] >= 2) die("branch with >2 child branches"); chB[q][nCh[q]++] = b; }
    rates.assign(K, m); if ((int)initRates.size() == K) rates = initRates; sumRates = accumulate(rates.begin(), rates.end(), 0.0);
    uclnMu = log(m) - 0.5 * sigma * sigma;
    // tip dating: placed fossils, DNA tips, morphological clock (TIP_DATING.md)
    if (placed.empty()) placed.assign(N, 0);
    if (dnaTip.empty()) { dnaTip.assign(N, 0); for (int v = 0; v < n; v++) dnaTip[v] = 1; }
    freeF.clear(); for (int f = n; f < N; f++) if (!placed[f]) freeF.push_back(f);
    if (!tipOn && (KM > 0 || nLeftSe > 0 || !opt.morphClock.empty())) die("morphology sections, left_se or --morph-clock need tip_dating 1 in the input");
    if (tipOn) {
        if (!hasClock) die("tip dating needs mode fast (use --no-data for a run without data)");
        for (int v = n; v < N; v++) if (dnaTip[v] && !placed[v]) die("fossil " + names[v] + " has DNA but is not placed");
        for (int b = 0; b < K; b++) if (bch[b] >= n && bch[b] < N && !dnaTip[bch[b]]) die("DNA branch ends at a tip that is not in dna_tips");
        string mc = opt.morphClock.empty() ? "strict" : opt.morphClock;
        mclk = mc == "strict" ? 0 : mc == "ln" ? 1 : mc == "igr" ? 2 : -1; if (mclk < 0) die("unknown --morph-clock " + mc + " (strict, ln or igr)");
        if (opt.morphRatePrior > 0) mRateP = opt.morphRatePrior;
        mT = opt.morphTime == "none" ? 0 : opt.morphTime == "trend" ? 1 : opt.morphTime == "shift" ? 2 : -1; if (mT < 0) die("unknown --morph-time " + opt.morphTime + " (none, trend or shift)");
        mTsd = opt.morphTimeSd; if (mTsd <= 0) die("--morph-time-sd must be positive");
        if (mT && useOrigin) die("--morph-time needs root conditioning (cond root)");
        if (mT) { tMT[0].val = tMT[1].val = 1.0; tMT[2].val = tMT[3].val = 0.5; }
        mHypP = mclk == 1 ? 3.0 : 10.0; if (opt.morphHyperRate > 0) mHypP = opt.morphHyperRate;
        mS = mclk == 1 ? 0.3 : 0.1;
        mRates.assign(KM, mM);
        mNode.assign(nNodes, 0);
        for (int b = 0; b < KM; b++) { if (mbpar[b] < N || mbpar[b] >= nNodes || mbch[b] >= nNodes) die("morph_branches: node out of range"); mNode[mbpar[b]] = 1; if (mbch[b] >= 0) mNode[mbch[b]] = 1; }
        for (int b = 0; b < KM; b++) { int c = mbch[b]; if (c >= 0 && c < N && c >= n && !placed[c]) die("morphology branch ends at fossil " + names[c] + ", which is not placed"); }
        tMRate.val = 0.5; tMMean.val = 0.3; tMSigma.val = 0.3; tMJoint.val = 0.1; tMSigR.val = 0.3;
        if (mFree) {   // morph_free: branches are nodes; the tree is rebuilt from the full tree (rebuildMorphTree)
            if (!mk.on) die("morph_free needs morph_mk"); if (KM > 0 || JM > 0) die("morph_free: no morph_branches or morph_terms");
            KM = nNodes; mbpar.assign(nNodes, -1); mbch.resize(nNodes); for (int v = 0; v < nNodes; v++) mbch[v] = v; mRates.assign(KM, mM);
            mk.NB = KM; mk.kids.assign(KM, {}); mk.leafRow.assign(KM, -1); mk.rootKids.clear(); mTip.assign(nNodes, 0); tMAlpha.val = 0.5; nMTip = 0;
            for (int r = 0; r < (int)mkBranch.size(); r++) { int v = mkBranch[r]; if (v < 0 || v >= N || mTip[v]) die("morph_mk (morph_free): row " + to_string(r) + " is not a tip, or a tip twice"); mTip[v] = 1; mk.leafRow[v] = r; nMTip++; }
            if (nMTip < 3) die("morph_free: fewer than 3 taxa with characters");
            for (int f = n; f < N; f++) if (mTip[f] && (placed[f] || dnaTip[f])) die("morph_free: fossil " + names[f] + " has characters and is placed or has DNA (not supported)");
            mk.setup(mkRows, mkL); if (LM <= 0) LM = mkL;
            if (mk.C * mk.Wmax > 64) die("morph_mk: too many states seen in one character for C gamma categories (C x slots must be at most 64)");
            rebuildMorphTree(true); drawAux(mRates, mM, mS);   // auxiliary rates start from their prior
        }
        else if (mk.on) {   // rooted morphology tree from morph_branches: children of a branch are the branches leaving its lower node
            mk.NB = KM; mk.kids.assign(KM, {}); mk.leafRow.assign(KM, -1); mk.rootKids.clear(); tMAlpha.val = 0.5;
            map<int, vector<int>> from; set<int> lowers; for (int b = 0; b < KM; b++) { from[mbpar[b]].push_back(b); if (mbch[b] >= N) lowers.insert(mbch[b]); }
            for (int b = 0; b < KM; b++) if (mbch[b] >= N) { auto it = from.find(mbch[b]); if (it == from.end()) die("morph_mk: internal branch with no branch below"); mk.kids[b] = it->second; }
            for (auto &q : from) if (!lowers.count(q.first)) { if (!mk.rootKids.empty()) die("morph_mk: morphology branches have more than one root"); mk.rootKids = q.second; }
            for (int r = 0; r < (int)mkBranch.size(); r++) { int b = mkBranch[r]; if (b < 0 || b >= KM || mbch[b] >= N || mk.leafRow[b] >= 0) die("morph_mk: branch " + to_string(b) + " is not a free tip branch"); mk.leafRow[b] = r; }
            for (int b = 0; b < KM; b++) if (mbch[b] < N && mk.leafRow[b] < 0) die("morph_mk: tip branch " + to_string(b) + " has no characters");
            function<void(int)> po = [&](int b) { for (int k : mk.kids[b]) po(k); mk.post.push_back(b); };
            mk.post.clear(); for (int b : mk.rootKids) po(b); if ((int)mk.post.size() != KM) die("morph_mk: morphology branches are not one tree");
            mk.setup(mkRows, mkL); if (LM <= 0) LM = mkL;
            if (mk.C * mk.Wmax > 64) die("morph_mk: too many states seen in one character for C gamma categories (C x slots must be at most 64)");
            for (int b = 0; b < KM; b++) if (mk.kids[b].size() > 8) die("morph_mk: a morphology node with more than 8 branches below it");
        }
    }
    // fossil windows: constant window density (Rev: 1/(max-min+2e-4)), hard bounds in the model
    lnWin = lnCalConst; for (int f = n; f < N; f++) lnWin -= log(winMax[f] - winMin[f] + 2e-4);
    // extant internal nodes and clock incidence
    isExtInt.assign(nNodes, 0); for (int v : extNode) isExtInt[v] = 1;
    nodeTerms.assign(nNodes, array<int, 4>{-1, -1, -1, -1}); nNodeTerms.assign(nNodes, 0);
    nodeBranches.assign(nNodes, array<int, 3>{-1, -1, -1}); nNodeBranches.assign(nNodes, 0);
    vector<int> termOfBranch(K, -1); for (int j = 0; j < J; j++) for (int b : tb[j]) termOfBranch[b] = j;
    bTerm = termOfBranch;
    for (int b = 0; b < K; b++) for (int v : {bpar[b], bch[b]}) if (v >= 0) {
        if (nNodeBranches[v] >= 3) die("extant node with >3 incident branches");
        nodeBranches[v][nNodeBranches[v]++] = b;
    }
    for (int v = 0; v < nNodes; v++) for (int i = 0; i < nNodeBranches[v]; i++) {
        int j = termOfBranch[nodeBranches[v][i]]; bool seen = false; for (int q = 0; q < nNodeTerms[v]; q++) if (nodeTerms[v][q] == j) seen = true;
        if (!seen) nodeTerms[v][nNodeTerms[v]++] = j;
    }
    tll.assign(J, 0.0);
    // constraints: laminar check, parent constraint, home constraint of each fossil, node of each constraint, labels
    vector<vector<char>> mem(nCons + 1, vector<char>(N, 0));
    for (int k = 0; k <= nCons; k++) for (int v : consMembers[k]) mem[k][v] = 1;
    parentCons.assign(nCons + 1, 0); parentCons[0] = -1;
    for (int k = 1; k <= nCons; k++) {
        int best = 0; size_t bs = N + 1;
        for (int q = 1; q <= nCons; q++) if (q != k && consMembers[q].size() > consMembers[k].size()) {
            bool sub = true; for (int v : consMembers[k]) if (!mem[q][v]) { sub = false; break; }
            if (sub && consMembers[q].size() < bs) { best = q; bs = consMembers[q].size(); }
        }
        parentCons[k] = best;
    }
    homeC.assign(N, 0);
    for (int f = n; f < N; f++) {
        int best = 0; size_t bs = N + 1; for (int k = 1; k <= nCons; k++) if (mem[k][f] && consMembers[k].size() < bs) { best = k; bs = consMembers[k].size(); }
        homeC[f] = best;
        if (best == 0 && !useOrigin && !placed[f]) die("root-conditioned model: fossil " + names[f] + " has no constraint below the root (not supported, see README)");
    }
    unitCons.clear(); unitFossils.clear();
    for (int k = 1; k <= nCons; k++) {
        bool fo = true; for (int v : consMembers[k]) if (v < n || placed[v]) { fo = false; break; }
        if (fo) { unitCons.push_back(k); unitFossils.push_back(consMembers[k]); }
    }
    // subtree tips for labelling
    vector<vector<int>> kids(nNodes); vector<int> order; order.reserve(nNodes);
    for (int v = 0; v < nNodes; v++) if (v >= N) kids[v] = {c0[v], c1[v]};
    vector<int> st{root};
    while (!st.empty()) { int v = st.back(); st.pop_back(); order.push_back(v); for (int k : kids[v]) st.push_back(k); }
    if ((int)order.size() != nNodes) die("initial tree is not connected");
    vector<vector<int>> tips(nNodes);
    for (auto it = order.rbegin(); it != order.rend(); ++it) { int v = *it; if (v < N) tips[v] = {v}; else { tips[v] = tips[c0[v]]; tips[v].insert(tips[v].end(), tips[c1[v]].begin(), tips[c1[v]].end()); sort(tips[v].begin(), tips[v].end()); } }
    x.assign(nCons + 1, -1);
    for (int k = 1; k <= nCons; k++) {
        int found = -1; vector<int> s = consMembers[k]; sort(s.begin(), s.end());
        for (int v = 0; v < nNodes; v++) if (tips[v].size() == s.size() && tips[v] == s) { found = v; break; }
        if (found < 0) die("initial tree violates constraint " + consName[k]);
        x[k] = found;
    }
    // daughter-stem rule: the two daughter crowns of v are the first extant nodes (or living species) below each child of v
    for (int f = n; f < N; f++) if (dsOf[f] >= 0) {
        int v = dsOf[f]; if (!isExtInt[v]) die("daughter_stem node of fossil " + names[f] + " is not a node of the living tree");
        auto hasExt = [&](int u) { return !tips[u].empty() && tips[u][0] < n; };   // tips sorted: extant species have the lowest indices
        int d[2] = {c0[v], c1[v]};
        for (int &u : d) { while (u >= N && !isExtInt[u]) u = hasExt(c0[u]) ? c0[u] : c1[u]; if (u >= n && u < N) die("daughter_stem: no living species below a child of the node of " + names[f]); }
        dsA[f] = d[0]; dsB[f] = d[1];
    }
    for (int f = n; f < N; f++) if (!inCrown(f)) die("initial tree breaks the crown/stem rule of fossil " + names[f]);
    region.assign(nCons + 1, {}); label.assign(nNodes, -1); pos.assign(nNodes, -1);
    for (int v = 0; v < nNodes; v++) {
        if (v == root && !useOrigin) continue; // no edge above the root
        int L = 0; size_t bs = N + 1;
        for (int k = 1; k <= nCons; k++) if (consMembers[k].size() < bs && consMembers[k].size() > tips[v].size()) {
            bool sub = true; for (int q : tips[v]) if (!mem[k][q]) { sub = false; break; }
            if (sub) { L = k; bs = consMembers[k].size(); }
        }
        for (int k = 1; k <= nCons; k++) if (x[k] == v) L = parentCons[k]; // the node of constraint k sits in its parent's region
        setLabel(v, L);
    }
    if ((opt.dnaTerms == "poisson" || (opt.dnaTerms == "auto" && tipOn)) && !obs.empty()) { dPois = true; int nj = (int)obs.size(); pA.assign(nj, 0.0); pB.assign(nj, 0.0); pC.assign(nj, 0.0);
        for (int j = 0; j < nj; j++) { double m = obs[j], sd = se[j], b = max(m / (sd * sd), 1.0 / sd), a = m * b; pA[j] = a; pB[j] = b; pC[j] = -0.5 * LN2PI - log(sd) - (a > 0 ? a * log(m) : 0.0) + b * m; }
        printf("DNA terms: Poisson-shaped, %d terms (the error grows with the length, as with the exact likelihood)\n", nj); }
    bool pcOK = tipOn && K > 0 && clk == 0 && (int)pcTip.size() == K;
    if (pcOK) for (int b = 0; b < K; b++) if (bch[b] >= n && bch[b] < N) pcOK = false;   // fossils with DNA: not supported
    if (opt.dnaPieces == 1 && !pcOK) die("--dna-pieces needs tip dating, DNA branches, --clock exp, the section dna_tip_of (scripts/ffbd_tipdate.py) and no fossil with DNA");
    if (opt.dnaPieces == -1 && tipOn && K > 0 && !pcOK) printf("DNA clock: one rate per branch of the living tree (one rate per piece, as RevBayes, needs --clock exp, the section dna_tip_of and no fossil with DNA)\n");
    if (pcOK && opt.dnaPieces != 0) {
        for (int b = 0; b < K; b++) { int lo = bch[b] >= 0 ? bch[b] : pcTip[b]; if (bch[b] < 0 && (lo < 0 || lo >= n || age[lo] != 0.0)) die("dna_tip_of: branch " + to_string(b));
            if (bch[b] >= n && bch[b] < N) die("--dna-pieces: fossils with DNA not supported"); if (!belowNode(lo, bpar[b])) die("dna_tip_of: branch " + to_string(b) + " is not a path"); }
        { vector<int> u(n, 0); for (int b = 0; b < K; b++) if (bch[b] < 0) { if (u[pcTip[b]]++) die("dna_tip_of: tip twice"); } }
        pr.assign(nNodes, m);
        for (int b = 0; b < K; b++) { int v = bch[b] >= 0 ? bch[b] : pcTip[b]; while (v != bpar[b]) { pr[v] = rates[b]; v = par[v]; } }
        Jp = J; J = 0; tll.clear(); nNodeTerms.assign(nNodes, 0); bTerm.assign(K, -1); hasClock = false; pc = true;
        tPR.val = 0.5; tPM.val = 0.3; tPJ.val = 0.1;
        printf("DNA clock: %d DNA terms, one exp rate per branch of the full tree (%d rates; a living branch split by fossils has one rate per piece, as RevBayes)\n", Jp, nNodes);
    }
    setupMoves();
    recomputeAll();
    tTS.val = 0.1; tCS.val = 0.1; tPair.val = 0.2;
    brAbove.assign(nNodes, -1); for (int b = 0; b < K; b++) if (bch[b] >= 0) brAbove[bch[b]] = b;
    tLam.val = tMu.val = tPsi.val = 0.3; tUD.val = 0.2; tRootS.val = 1.0; tRootCo.val = 1.0; tOrigin.val = 2.0; tRate.val = 0.5; tMean.val = 0.3; tJoint.val = 0.1; tVec.val = 0.05; tSigma.val = 0.2;
    for (int i = 1; i < nInt; i++) for (int w = 0; w < 4; w++) tuneFor(w, i).val = w == 3 ? 0.2 : 0.3;
    tDiff[0].val = tDiff[1].val = 0.5; tDiff[2].val = tDiff[3].val = 0.02; tDiff[4].val = tDiff[5].val = 0.2; tDiff[6].val = tDiff[7].val = 0.5; tDiff[8].val = tDiff[9].val = 0.02;
}

void Chain::setLabel(int v, int L) {
    if (label[v] == L) return;
    if (label[v] >= 0) { auto &r = region[label[v]]; int i = pos[v]; int b = r.back(); r[i] = b; pos[b] = i; r.pop_back(); }
    label[v] = L;
    if (L >= 0) { auto &r = region[L]; pos[v] = (int)r.size(); r.push_back(v); } else pos[v] = -1;
}

double Chain::lnFBDFull(const SkyFBD &p) const {
    if (p.off) return 0.0;
    double s = 0; int nsa = 0;
    for (int f = n; f < N; f++) {
        s -= p.lnD(age[f]);
        if (sa[f]) { s += p.lnPsi(age[f]); nsa++; } else s += p.lnPsi(age[f]) + p.lnE(age[f]);
    }
    for (int v = N; v < nNodes; v++) {
        s += p.lnD(age[v]);
        if (!isSAParent(v) && (useOrigin || v != root)) s += p.lnLam(age[v]);
    }
    if (useOrigin) s += p.lnD(origin); else s += p.lnD(age[root]);
    s += n * log(p.rho);
    s += (N - nsa - 1) * LN2 - lgamma(N + 1.0);
    return s;
}

void Chain::recomputeAll() {
    P.set(lamV, muV, psiV, rho);
    lnFBD = lnFBDFull(P);
    lnRoot = useOrigin ? originPrior.ln(origin) : rootPrior.ln(age[root]);
    lnHyper = lnHyperFull();
    sumRates = accumulate(rates.begin(), rates.end(), 0.0);
    lnRatePrior = hasClock ? rateLnPrior() : 0.0;
    lnData = 0; for (int j = 0; j < J; j++) { tll[j] = useData ? termLL(j) : 0.0; lnData += tll[j]; }
    if (pc) { lnPc = pcLL(); lnPcP = pcPrior(m); }
    if (tipOn) { if (mFree) rebuildMorphTree(true); if (mk.on) { mk.init = false; lnMorph = useData ? mkLL(mRates, mM, mA, true) : 0.0; mk.commit(); } else lnMorph = morphLLGiven(mRates, mM); lnMorphP = morphPriorGiven(mRates, mM, mS); }
}

void Chain::prune(int p, int s, int g) {
    par[s] = g;
    if (g == -1) root = s; else { if (c0[g] == p) c0[g] = s; else c1[g] = s; }
}
void Chain::attach(int p, int f, int c, double a) {
    int g2 = par[c]; par[c] = p; par[f] = p; c0[p] = f; c1[p] = c; par[p] = g2; age[p] = a;
    if (g2 == -1) root = p; else { if (c0[g2] == c) c0[g2] = p; else c1[g2] = p; }
}

// morph_free: the morphology tree from the full tree. A node is kept if it is a tip with characters or has such tips below both
// children; branch v (kept, not the top kept node) runs up to its nearest kept ancestor. A branch whose children changed, or that was
// not a branch before, is recomputed in full (mk.force). clearForce: the tree is the one of the cached likelihood (start, rejected move).
void Chain::rebuildMorphTree(bool clearForce) {
    mOrd.clear(); mStk.assign(1, root);
    while (!mStk.empty()) { int v = mStk.back(); mStk.pop_back(); mOrd.push_back(v); if (v >= N) { mStk.push_back(c1[v]); mStk.push_back(c0[v]); } }   // pre-order
    mHas.assign(nNodes, 0); mKeep.assign(nNodes, 0); mAnc.assign(nNodes, -1);
    for (auto it = mOrd.rbegin(); it != mOrd.rend(); ++it) { int v = *it;
        if (v < N) mHas[v] = mKeep[v] = mTip[v]; else { mHas[v] = mHas[c0[v]] || mHas[c1[v]]; mKeep[v] = mHas[c0[v]] && mHas[c1[v]]; } }
    if ((int)mNk.size() != nNodes) mNk.assign(nNodes, {});
    for (auto &k : mNk) k.clear();
    int top = -1;
    for (int v : mOrd) {
        if (v != root) { int u = par[v]; mAnc[v] = mKeep[u] ? u : mAnc[u]; }
        if (mKeep[v] && mAnc[v] < 0 && top < 0) top = v;
        if (mKeep[v] && mAnc[v] >= 0) mNk[mAnc[v]].push_back(v);
    }
    mk.post.clear();
    for (auto it = mOrd.rbegin(); it != mOrd.rend(); ++it) { int v = *it;
        int np = (mKeep[v] && v != top) ? mAnc[v] : -1;
        if (np >= 0 && (mbpar[v] < 0 || mNk[v] != mk.kids[v])) mk.forceB[v] = 1;
        mbpar[v] = np; mNode[v] = mKeep[v]; swap(mk.kids[v], mNk[v]);
        if (np >= 0) mk.post.push_back(v);
    }
    mk.rootKids = mk.kids[top];
    if (clearForce) fill(mk.forceB.begin(), mk.forceB.end(), 0);
}

// ---- proposals --------------------------------------------------------------------------------
bool Chain::moveNode() {
    int v = N + rng.below(N - 1);
    if (v == root && !useOrigin) return false;
    if (isSAParent(v)) return false;
    double lo = max(age[c0[v]], age[c1[v]]), hi = top(v);
    if (calLo[v] >= 0) { lo = max(lo, calLo[v]); hi = min(hi, calHi[v]); }
    if (hi <= lo) return false;
    double oldA = age[v], newA = lo + rng.u() * (hi - lo);
    double dF = P.lnD(newA) - P.lnD(oldA);
    if (nShift) dF += P.lnLam(newA) - P.lnLam(oldA);
    double dD = 0, dP = 0;
    array<double, 4> nv{};
    bool tdv = timeDep && nNodeBranches[v] > 0;
    if (tdv) dP -= localRateP(nodeBranches12(v), nNodeBranches[v]);
    age[v] = newA;
    if (tdv) dP += localRateP(nodeBranches12(v), nNodeBranches[v]);
    if (useData && nNodeTerms[v] > 0) for (int i = 0; i < nNodeTerms[v]; i++) { int j = nodeTerms[v][i]; nv[i] = termLL(j); dD += nv[i] - tll[j]; }
    bool mv_ = (tipOn && mNode[v]) || pc; double dM = mv_ ? dMorph() : 0.0;
    if (log(rng.u()) < betaF * dF + beta * dD + dP + dM) {
        lnFBD += dF; lnData += dD; lnRatePrior += dP; if (mv_) commitMorph();
        if (useData) for (int i = 0; i < nNodeTerms[v]; i++) tll[nodeTerms[v][i]] = nv[i];
        return true;
    }
    age[v] = oldA; return false;
}

bool Chain::moveCoupled() {
    if (!hasClock || K == 0) return false;
    int v = extNode[rng.below((int)extNode.size())];
    if (v == root && !useOrigin) return false;
    if (isSAParent(v)) return false;
    double lo = max(age[c0[v]], age[c1[v]]), hi = top(v);
    if (calLo[v] >= 0) { lo = max(lo, calLo[v]); hi = min(hi, calHi[v]); }
    if (hi <= lo) return false;
    double oldA = age[v], newA = lo + rng.u() * (hi - lo);
    double dF = P.lnD(newA) - P.lnD(oldA);
    if (nShift) dF += P.lnLam(newA) - P.lnLam(oldA);
    int nb = nNodeBranches[v]; array<double, 3> oldT{}, newT{}, oldR{}, newR{};
    for (int i = 0; i < nb; i++) { oldT[i] = branchTime(nodeBranches[v][i]); }
    array<int, 12> S{}; int nS = 0; double before = 0;
    if (clk >= 2) { nS = rateSet(nodeBranches[v].data(), nb, S); before = localRateP(S, nS); }
    age[v] = newA;
    double hast = 0, dP = 0;
    for (int i = 0; i < nb; i++) {
        int b = nodeBranches[v][i]; newT[i] = branchTime(b);
        if (newT[i] <= 0 || oldT[i] <= 0) { age[v] = oldA; return false; }
        oldR[i] = rates[b]; newR[i] = oldR[i] * oldT[i] / newT[i];
        if (!rateIn(newR[i])) { age[v] = oldA; return false; }
        hast += log(oldT[i] / newT[i]); if (clk < 2) dP += lnRateP1(newR[i]) - lnRateP1(oldR[i]);
    }
    if (clk >= 2) { for (int i = 0; i < nb; i++) rates[nodeBranches[v][i]] = newR[i]; dP = localRateP(S, nS) - before; for (int i = 0; i < nb; i++) rates[nodeBranches[v][i]] = oldR[i]; }
    bool mv_ = (tipOn && mNode[v]) || pc; double dM = mv_ ? dMorph() : 0.0;
    if (log(rng.u()) < betaF * dF + dP + hast + dM) {
        lnFBD += dF; lnRatePrior += dP; if (mv_) commitMorph();
        for (int i = 0; i < nb; i++) { rates[nodeBranches[v][i]] = newR[i]; sumRates += newR[i] - oldR[i]; }
        return true;
    }
    age[v] = oldA; return false;
}

// node_pair_coupled: an extant internal node v and its extant parent p (not the root) scaled together, a -> c a for both, with the rates
// of every extant branch at v or p changed so that rate x time stays the same (as node_slide_coupled). The phylogram terms do not
// change. It moves two nodes joined by a very short branch, which single-node moves can hardly move: one node cannot move far from
// the other without a very low or very high rate on the short branch.
//   ln Hastings = 2 ln c + sum over the changed branches of ln(t_old / t_new);  ln c uniform on (-w/2, w/2), w tuned.
bool Chain::movePair() {
    if (!hasClock || K == 0) return false;
    int v = extNode[rng.below((int)extNode.size())];
    if (v == root || brAbove[v] < 0) return false;
    int p = bpar[brAbove[v]];
    if (p == root || isSAParent(v) || isSAParent(p)) return false;
    double lc = tPair.val * (rng.u() - 0.5), c = exp(lc);
    double oV = age[v], oP = age[p], nV = oV * c, nP = oP * c;
    // the full tree: nodes between v and p (fossil attachments) keep their ages, so v stays below its parent and p above its children
    if (!(nV > max(age[c0[v]], age[c1[v]]))) return false;
    if (!(nV < (par[v] == p ? nP : age[par[v]]))) return false;
    for (int ch : {c0[p], c1[p]}) { double a = ch == v ? nV : age[ch]; if (!(nP > a)) return false; }
    if (!(nP < top(p))) return false;
    for (int u : {v, p}) { double a = u == v ? nV : nP; if (calLo[u] >= 0 && (a < calLo[u] || a > calHi[u])) return false; }
    double dF = P.lnD(nV) - P.lnD(oV) + P.lnD(nP) - P.lnD(oP);
    if (nShift) dF += P.lnLam(nV) - P.lnLam(oV) + P.lnLam(nP) - P.lnLam(oP);
    int B[6]; int nb = 0;
    for (int u : {v, p}) for (int i = 0; i < nNodeBranches[u]; i++) { int b = nodeBranches[u][i]; bool seen = false;
        for (int q = 0; q < nb; q++) if (B[q] == b) seen = true; if (!seen) B[nb++] = b; }
    double oldT[6], oldR[6], newR[6];
    for (int i = 0; i < nb; i++) { oldT[i] = branchTime(B[i]); oldR[i] = rates[B[i]]; }
    vector<int> S; if (clk >= 2) { auto add = [&](int b) { for (int x : S) if (x == b) return; S.push_back(b); };
        for (int i = 0; i < nb; i++) { add(B[i]); if (clk == 4) for (int q = 0; q < nCh[B[i]]; q++) add(chB[B[i]][q]); } }
    double before = 0; for (int b : S) before += lnRateB(b);
    age[v] = nV; age[p] = nP;
    double hast = 2.0 * lc, dP = 0;
    for (int i = 0; i < nb; i++) {
        double t = branchTime(B[i]);
        if (t <= 0 || oldT[i] <= 0) { age[v] = oV; age[p] = oP; return false; }
        newR[i] = oldR[i] * oldT[i] / t;
        if (!rateIn(newR[i])) { age[v] = oV; age[p] = oP; return false; }
        hast += log(oldT[i] / t); if (clk < 2) dP += lnRateP1(newR[i]) - lnRateP1(oldR[i]);
    }
    if (clk >= 2) { for (int i = 0; i < nb; i++) rates[B[i]] = newR[i]; double after = 0; for (int b : S) after += lnRateB(b); dP = after - before;
        for (int i = 0; i < nb; i++) rates[B[i]] = oldR[i]; }
    bool mv_ = (tipOn && (mNode[v] || mNode[p])) || pc; double dM = mv_ ? dMorph() : 0.0;
    if (log(rng.u()) < betaF * dF + dP + hast + dM) {
        lnFBD += dF; lnRatePrior += dP; if (mv_) commitMorph();
        for (int i = 0; i < nb; i++) { rates[B[i]] = newR[i]; sumRates += newR[i] - oldR[i]; }
        return true;
    }
    age[v] = oV; age[p] = oP; return false;
}

bool Chain::moveFossilAge() {
    if (mF == 0) return false;
    int f = n + rng.below(mF);
    double lo = winMin[f], hi = winMax[f];
    if (hi <= lo) return false;
    if (tipOn && (placed[f] || (mFree && mTip[f]) || pc)) {
        // tip dating: the age of a placed fossil (or of a fossil with characters, morph_free) (and of its parent, when it is a sampled ancestor) sets the time of data branches
        int p = par[f]; double oldF = age[f], oldP = age[p], a, dF;
        if (sa[f]) { lo = max(lo, age[sib(f)]); hi = min(hi, top(p)); if (hi <= lo) return false; a = lo + rng.u() * (hi - lo); dF = nShift ? P.lnPsi(a) - P.lnPsi(oldF) : 0.0; age[f] = a; age[p] = a; }
        else { hi = min(hi, age[p]); if (hi <= lo) return false; a = lo + rng.u() * (hi - lo);
            dF = (P.lnE(a) - P.lnD(a)) - (P.lnE(oldF) - P.lnD(oldF)); if (nShift) dF += P.lnPsi(a) - P.lnPsi(oldF); age[f] = a; }
        bool dn = nNodeBranches[f] > 0 || nNodeBranches[p] > 0, mo = mNode[f] || mNode[p] || pc;
        double dX = (dn ? dDNAFull() : 0.0) + (mo ? dMorph() : 0.0);
        if (log(rng.u()) < betaF * dF + dX) { lnFBD += dF; if (dn) commitDNAFull(); if (mo) commitMorph(); return true; }
        age[f] = oldF; age[p] = oldP; return false;
    }
    if (sa[f]) {
        int p = par[f]; int s = sib(f);
        lo = max(lo, age[s]); hi = min(hi, top(p));
        if (hi <= lo) return false;
        double a = lo + rng.u() * (hi - lo);
        if (nShift == 0) { age[f] = a; age[p] = a; return true; }   // constant rates: the target is flat in the SA age
        double dS = P.lnPsi(a) - P.lnPsi(age[f]);                     // shifts: psi of the interval holding the sampled ancestor
        if (log(rng.u()) < betaF * dS) { age[f] = a; age[p] = a; lnFBD += dS; return true; }
        return false;
    }
    hi = min(hi, age[par[f]]); if (hi <= lo) return false;
    double oldA = age[f], newA = lo + rng.u() * (hi - lo);
    double dF = (P.lnE(newA) - P.lnD(newA)) - (P.lnE(oldA) - P.lnD(oldA));
    if (nShift) dF += P.lnPsi(newA) - P.lnPsi(oldA);
    if (log(rng.u()) < betaF * dF) { age[f] = newA; lnFBD += dF; return true; }
    return false;
}

int Chain::pickRegion(int C, int p, int f) {
    const auto &arr = region[C];
    bool hasF = (label[f] == C), hasP = (label[p] == C);
    int k = (int)arr.size() - (hasF ? 1 : 0) - (hasP ? 1 : 0);
    int extra = (C != 0 && x[C] != p) ? 1 : 0;
    int total = k + extra;
    if (total <= 0) return -1;
    int r = rng.below(total);
    if (r == k) return x[C];
    int c; do { c = arr[rng.below((int)arr.size())]; } while (c == f || c == p);
    return c;
}

bool Chain::eligible(int y, int C, int p, int f) const {
    if (y == p || y == f) return false;
    if (y == root && !useOrigin) return false;
    if (C != 0 && y == x[C]) return true;
    return label[y] == C;
}

int Chain::neighbors(int c, int C, int p, int f, array<int, 4> &out) const {
    int k = 0;
    int pc = par[c];
    if (pc != -1) {
        // edge above pc (the root has one only in origin mode)
        if ((par[pc] != -1 || useOrigin) && eligible(pc, C, p, f)) out[k++] = pc;
        int sb = (c0[pc] == c) ? c1[pc] : c0[pc];
        if (eligible(sb, C, p, f)) out[k++] = sb;
    }
    if (c >= N) { if (eligible(c0[c], C, p, f)) out[k++] = c0[c]; if (eligible(c1[c], C, p, f)) out[k++] = c1[c]; }
    return k;
}

bool Chain::moveRegraft(bool local) {
    if (mF == 0) return false;
    int f;
    if (tipOn) { if (freeF.empty()) return false; f = freeF[rng.below((int)freeF.size())]; } else f = n + rng.below(mF);
    int p = par[f], s = (c0[p] == f) ? c1[p] : c0[p], g = par[p];
    if (p == root && !useOrigin) return false;
    if (s < N && sa[s]) return false;
    int C = homeC[f]; bool saF = sa[f] != 0; double ageF = age[f], oldAgeP = age[p];
    int A = (C == 0) ? -1 : (x[C] == p ? s : x[C]);
    int c = -1; double hast = 0.0;
    if (!local) { c = pickRegion(C, p, f); if (c < 0) return false; }
    prune(p, s, g);
    if (local) {
        array<int, 4> e1{}, e2{}; int ns = neighbors(s, C, p, f, e1);
        if (ns == 0) { attach(p, f, s, oldAgeP); return false; }
        c = e1[rng.below(ns)];
        int nc = neighbors(c, C, p, f, e2);
        hast += log((double)ns) - log((double)nc);
    }
    // crown option: the new attachment (p inserted on the edge above c) must be strictly inside the crown, i.e. the crown node is a proper ancestor of c
    if (crownOf[f] >= 0 && !belowNode(c, crownOf[f])) { attach(p, f, s, oldAgeP); return false; }
    // stem option: the new attachment must not be inside the crown (attaching on the crown node's own stem edge, c == v, is allowed)
    if (stemOf[f] >= 0 && belowNode(c, stemOf[f])) { attach(p, f, s, oldAgeP); return false; }
    // daughter-stem option: inside the crown (checked above) and in neither daughter crown (the daughters' own stem edges are allowed)
    if (dsOf[f] >= 0 && (belowNode(c, dsA[f]) || belowNode(c, dsB[f]))) { attach(p, f, s, oldAgeP); return false; }
    double topC = par[c] == -1 ? origin : age[par[c]];
    double dF = 0, newA = oldAgeP, logR = 0;
    if (saF) {
        if (!(age[c] < ageF && ageF < topC)) { attach(p, f, s, oldAgeP); return false; }
        newA = ageF; logR = hast;
    } else {
        double lo = max(age[c], ageF), hi = topC;
        if (hi <= lo) { attach(p, f, s, oldAgeP); return false; }
        newA = lo + rng.u() * (hi - lo);
        double rangeOld = (par[s] == -1 ? origin : age[par[s]]) - max(age[s], ageF);
        dF = P.lnD(newA) - P.lnD(oldAgeP);
        if (nShift) dF += P.lnLam(newA) - P.lnLam(oldAgeP);
        logR = betaF * dF + hast + log(hi - lo) - log(rangeOld);
    }
    auto relabel = [&]() { if (C != 0) { int xNew = (c == A) ? p : A; x[C] = xNew; setLabel(p, xNew == p ? parentCons[C] : C); setLabel(A, xNew == A ? parentCons[C] : C); } };
    bool mt = mFree && mTip[f];
    if (mt || pc) {   // morph_free: a fossil with characters; the morphology tree changes (--dna-pieces: the DNA pieces change)
        attach(p, f, c, newA); if (mt) rebuildMorphTree(); double dM = dMorph();
        if (log(rng.u()) < logR + dM) { lnFBD += dF; commitMorph(); relabel(); return true; }
        if (mt) mk.clearPending(); prune(p, c, par[p]); attach(p, f, s, oldAgeP); if (mt) rebuildMorphTree(true); return false;
    }
    if (log(rng.u()) < logR) {
        attach(p, f, c, newA);
        lnFBD += dF;
        relabel();
        return true;
    }
    attach(p, f, s, oldAgeP);
    return false;
}

bool Chain::moveUnit() {
    // regraft_clade: a constraint with fossils only (a clade of fossils, e.g. two species of one fossil genus) is pruned with the node
    // above it and attached on another edge of its parent constraint's region, as regraft_global does for one fossil: the clade's
    // root u plays the part of the fossil tip, and the new node age is uniform between max(age of the edge's lower end, age[u]) and
    // the edge's upper end. Inside the clade nothing changes. Crown, stem and daughter-stem rules of its fossils are checked at the
    // new edge.
    if (unitCons.empty()) return false;
    int q = rng.below((int)unitCons.size()), K = unitCons[q], u = x[K];
    int p = par[u]; if (p < 0) return false;
    int s = (c0[p] == u) ? c1[p] : c0[p], g = par[p];
    if (p == root && !useOrigin) return false;
    if (s < N && sa[s]) return false;
    int C = parentCons[K]; double ageU = age[u], oldAgeP = age[p];
    int A = (C == 0) ? -1 : (x[C] == p ? s : x[C]);
    int c = pickRegion(C, p, u); if (c < 0) return false;
    prune(p, s, g);
    for (int f : unitFossils[q]) {
        if ((crownOf[f] >= 0 && !belowNode(c, crownOf[f])) || (stemOf[f] >= 0 && belowNode(c, stemOf[f])) ||
            (dsOf[f] >= 0 && (belowNode(c, dsA[f]) || belowNode(c, dsB[f])))) { attach(p, u, s, oldAgeP); return false; }
    }
    double topC = par[c] == -1 ? origin : age[par[c]];
    double lo = max(age[c], ageU), hi = topC;
    if (hi <= lo) { attach(p, u, s, oldAgeP); return false; }
    double newA = lo + rng.u() * (hi - lo);
    double rangeOld = (par[s] == -1 ? origin : age[par[s]]) - max(age[s], ageU);
    double dF = P.lnD(newA) - P.lnD(oldAgeP);
    if (nShift) dF += P.lnLam(newA) - P.lnLam(oldAgeP);
    bool mu_ = false; if (mFree) for (int f : unitFossils[q]) if (mTip[f]) mu_ = true;
    if (mu_ || pc) {   // morph_free: the clade holds fossils with characters (--dna-pieces: the DNA pieces change)
        attach(p, u, c, newA); if (mu_) rebuildMorphTree(); double dM = dMorph();
        if (log(rng.u()) < betaF * dF + log(hi - lo) - log(rangeOld) + dM) { lnFBD += dF; commitMorph();
            if (C != 0) { int xNew = (c == A) ? p : A; x[C] = xNew; setLabel(p, xNew == p ? parentCons[C] : C); setLabel(A, xNew == A ? parentCons[C] : C); }
            return true; }
        if (mu_) mk.clearPending(); prune(p, c, par[p]); attach(p, u, s, oldAgeP); if (mu_) rebuildMorphTree(true); return false;
    }
    if (log(rng.u()) < betaF * dF + log(hi - lo) - log(rangeOld)) {
        attach(p, u, c, newA);
        lnFBD += dF;
        if (C != 0) {
            int xNew = (c == A) ? p : A;
            x[C] = xNew;
            setLabel(p, xNew == p ? parentCons[C] : C);
            setLabel(A, xNew == A ? parentCons[C] : C);
        }
        return true;
    }
    attach(p, u, s, oldAgeP);
    return false;
}

// morph_free: the clades made of free fossils only (no living species, no placed fossil, no fossil with DNA), all of one home
// constraint C, none of whose nodes is a constraint node. A group of fossils that share characters sits together; regraft_global
// moves one fossil at a time, so the group can only move by breaking up, which the characters resist. regraft_fossil_clade moves
// the whole group (TIP_DATING.md).
int Chain::fossilCladeList(vector<int> &out) const {
    out.clear();
    vector<char> isX(nNodes, 0); for (int k = 1; k <= nCons; k++) if (x[k] >= 0) isX[x[k]] = 1;
    vector<int> st(nNodes, -1), order, stk{root}; order.reserve(nNodes);
    while (!stk.empty()) { int v = stk.back(); stk.pop_back(); order.push_back(v); if (v >= N) { stk.push_back(c0[v]); stk.push_back(c1[v]); } }
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        int v = *it;
        if (v < N) st[v] = (v >= n && !placed[v] && !dnaTip[v]) ? homeC[v] : -1;
        else { int a = st[c0[v]], b = st[c1[v]]; st[v] = (a >= 0 && a == b && label[v] == a && !isX[v] && v != root) ? a : -1; if (st[v] >= 0) out.push_back(v); }
    }
    return (int)out.size();
}

bool Chain::moveFossilClade() {
    // regraft_fossil_clade: a clade of free fossils only (fossilCladeList), drawn uniformly, is pruned with the node above it and
    // attached on another edge of its home constraint's region, as regraft_clade does for a constraint of fossils. Inside the clade
    // nothing changes. The number of such clades can change with the move (Hastings term log K_before - log K_after).
    vector<int> Lst; int K0 = fossilCladeList(Lst); if (K0 == 0) return false;
    int u = Lst[rng.below(K0)];
    int p = par[u]; if (p < 0) return false;
    int s = (c0[p] == u) ? c1[p] : c0[p], g = par[p];
    if (p == root && !useOrigin) return false;
    if (s < N && sa[s]) return false;
    vector<int> fos, stk{u}; while (!stk.empty()) { int v = stk.back(); stk.pop_back(); if (v < N) fos.push_back(v); else { stk.push_back(c0[v]); stk.push_back(c1[v]); } }
    int C = homeC[fos[0]]; double ageU = age[u], oldAgeP = age[p];
    int A = (C == 0) ? -1 : (x[C] == p ? s : x[C]);
    int c = pickRegion(C, p, u); if (c < 0) return false;
    prune(p, s, g);
    if (belowNode(c, u)) { attach(p, u, s, oldAgeP); return false; }   // an edge inside the clade itself
    for (int f : fos) {
        if ((crownOf[f] >= 0 && !belowNode(c, crownOf[f])) || (stemOf[f] >= 0 && belowNode(c, stemOf[f])) ||
            (dsOf[f] >= 0 && (belowNode(c, dsA[f]) || belowNode(c, dsB[f])))) { attach(p, u, s, oldAgeP); return false; }
    }
    double topC = par[c] == -1 ? origin : age[par[c]];
    double lo = max(age[c], ageU), hi = topC;
    if (hi <= lo) { attach(p, u, s, oldAgeP); return false; }
    double newA = lo + rng.u() * (hi - lo);
    double rangeOld = (par[s] == -1 ? origin : age[par[s]]) - max(age[s], ageU);
    double dF = P.lnD(newA) - P.lnD(oldAgeP);
    if (nShift) dF += P.lnLam(newA) - P.lnLam(oldAgeP);
    bool mu_ = false; for (int f : fos) if (mTip[f]) mu_ = true;
    int oldLabelP = label[p];
    attach(p, u, c, newA);
    int xOld = C != 0 ? x[C] : -1;
    if (C != 0) { int xNew = (c == A) ? p : A; x[C] = xNew; setLabel(p, xNew == p ? parentCons[C] : C); setLabel(A, xNew == A ? parentCons[C] : C); }
    int K1 = fossilCladeList(Lst);
    double dM = 0; if (mu_ || pc) { if (mu_) rebuildMorphTree(); dM = dMorph(); }
    if (log(rng.u()) < betaF * dF + log(hi - lo) - log(rangeOld) + log((double)K0) - log((double)K1) + dM) {
        lnFBD += dF; if (mu_ || pc) commitMorph(); return true;
    }
    if (C != 0) { int Aold = A; x[C] = xOld; setLabel(Aold, xOld == Aold ? parentCons[C] : C); }
    if (mu_) mk.clearPending();
    prune(p, c, par[p]); attach(p, u, s, oldAgeP); setLabel(p, oldLabelP);
    if (mu_) rebuildMorphTree(true);
    return false;
}

// --rb-sa-move (testing only, validation test 3b): imitates RevBayes mvCollapseExpandFossilBranch by drawing the expanded parent age
// above the fossil's window maximum instead of above its current age. That move is NOT reversible: a collapse can be accepted whose
// reverse expansion is impossible (parent age below the window maximum). Never use it for dating; the default move is exact.
bool Chain::moveCollapseExpand() {
    if (mF == 0) return false;
    int f = n + rng.below(mF);
    int p = par[f]; int s = sib(f); double t = age[f];
    // tip dating: when the parent of a placed fossil is an end of a data branch, its age changes data terms
    bool dat = tipOn && (placed[f] || (mFree && mTip[f])), dn = dat && nNodeBranches[p] > 0, mo = (dat && mNode[p]) || pc;
    if (sa[f]) {
        double hi = top(p), lo = opt.rbSA ? winMax[f] : t;
        if (hi <= lo) return false;
        double a = lo + rng.u() * (hi - lo);
        double dF = P.lnLam(a) + P.lnE(t) + P.lnD(a) - P.lnD(t) + (P.off ? 0.0 : LN2);
        if (dn || mo) {
            age[p] = a; double dX = (dn ? dDNAFull() : 0.0) + (mo ? dMorph() : 0.0);
            if (log(rng.u()) < betaF * dF + log(hi - lo) + dX) { sa[f] = 0; lnFBD += dF; if (dn) commitDNAFull(); if (mo) commitMorph(); return true; }
            age[p] = t; return false;
        }
        if (log(rng.u()) < betaF * dF + log(hi - lo)) { age[p] = a; sa[f] = 0; lnFBD += dF; return true; }
        return false;
    }
    if (p == root && !useOrigin) return false;
    if (age[s] >= t) return false;
    if (s < N && sa[s]) return false;
    double hi = top(p), lo = opt.rbSA ? winMax[f] : t;
    if (hi <= lo) return false;
    double dF = -(P.lnLam(age[p]) + P.lnE(t) + P.lnD(age[p]) - P.lnD(t) + (P.off ? 0.0 : LN2));
    if (dn || mo) {
        double oldP = age[p]; age[p] = t; double dX = (dn ? dDNAFull() : 0.0) + (mo ? dMorph() : 0.0);
        if (log(rng.u()) < betaF * dF - log(hi - lo) + dX) { sa[f] = 1; lnFBD += dF; if (dn) commitDNAFull(); if (mo) commitMorph(); return true; }
        age[p] = oldP; return false;
    }
    if (log(rng.u()) < betaF * dF - log(hi - lo)) { age[p] = t; sa[f] = 1; lnFBD += dF; return true; }
    return false;
}

bool Chain::moveRoot(bool coupled) {
    if (useOrigin) return false; // origin mode: the root is an ordinary node
    Tune &tn = coupled ? tRootCo : tRootS;
    double oldA = age[root], newA = oldA + (rng.u() - 0.5) * 2.0 * tn.val;
    double lo = max(age[c0[root]], age[c1[root]]);
    if (newA <= lo) return false;
    if (calLo[root] >= 0 && (newA < calLo[root] || newA > calHi[root])) return false;
    double dP0 = rootPrior.ln(newA) - lnRoot;
    if (!isfinite(dP0)) return false;
    double dF = 2.0 * (P.lnD(newA) - P.lnD(oldA));
    bool ext = isExtInt[root] != 0;
    if (coupled && ext && hasClock) {
        int nb = nNodeBranches[root]; array<double, 3> oT{}, nT{}, oR{}, nR{};
        for (int i = 0; i < nb; i++) oT[i] = branchTime(nodeBranches[root][i]);
        array<int, 12> S{}; int nS = 0; double before = 0;
        if (clk >= 2) { nS = rateSet(nodeBranches[root].data(), nb, S); before = localRateP(S, nS); }
        age[root] = newA;
        double hast = 0, dP = 0;
        for (int i = 0; i < nb; i++) { int b = nodeBranches[root][i]; nT[i] = branchTime(b); oR[i] = rates[b]; nR[i] = oR[i] * oT[i] / nT[i]; hast += log(oT[i] / nT[i]); if (clk < 2) dP += lnRateP1(nR[i]) - lnRateP1(oR[i]); }
        for (int i = 0; i < nb; i++) if (!rateIn(nR[i])) { age[root] = oldA; return false; }
        if (clk >= 2) { for (int i = 0; i < nb; i++) rates[nodeBranches[root][i]] = nR[i]; dP = localRateP(S, nS) - before; for (int i = 0; i < nb; i++) rates[nodeBranches[root][i]] = oR[i]; }
        bool mv_ = (tipOn && (mNode[root] || mT)) || pc; double dM = mv_ ? dMorph() : 0.0;
        if (log(rng.u()) < betaF * dF + dP0 + dP + hast + dM) {
            lnFBD += dF; lnRoot += dP0; lnRatePrior += dP; if (mv_) commitMorph();
            for (int i = 0; i < nb; i++) { rates[nodeBranches[root][i]] = nR[i]; sumRates += nR[i] - oR[i]; }
            return true;
        }
        age[root] = oldA; return false;
    }
    double dD = 0, dPt = 0; array<double, 4> nv{};
    bool tdv = timeDep && ext && nNodeBranches[root] > 0;
    if (tdv) dPt -= localRateP(nodeBranches12(root), nNodeBranches[root]);
    age[root] = newA;
    if (tdv) dPt += localRateP(nodeBranches12(root), nNodeBranches[root]);
    if (useData && ext) for (int i = 0; i < nNodeTerms[root]; i++) { int j = nodeTerms[root][i]; nv[i] = termLL(j); dD += nv[i] - tll[j]; }
    bool mv_ = (tipOn && (mNode[root] || mT)) || pc; double dM = mv_ ? dMorph() : 0.0;
    if (log(rng.u()) < betaF * dF + dP0 + beta * dD + dPt + dM) {
        lnFBD += dF; lnRoot += dP0; lnData += dD; lnRatePrior += dPt; if (mv_) commitMorph();
        if (useData && ext) for (int i = 0; i < nNodeTerms[root]; i++) tll[nodeTerms[root][i]] = nv[i];
        return true;
    }
    age[root] = oldA; return false;
}

bool Chain::moveOrigin() {
    if (!useOrigin) return false;
    double oldO = origin, newO = oldO + (rng.u() - 0.5) * 2.0 * tOrigin.val;
    if (newO <= age[root]) return false;
    double dP = originPrior.ln(newO) - lnRoot; if (!isfinite(dP)) return false;
    double dF = P.lnD(newO) - P.lnD(oldO);
    if (log(rng.u()) < betaF * dF + dP) { origin = newO; lnFBD += dF; lnRoot += dP; return true; }
    return false;
}

bool Chain::moveRate() {
    if (K == 0) return false;
    int b = rng.below(K);
    double c = exp(tRate.val * (rng.u() - 0.5)), oldR = rates[b], newR = oldR * c;
    if (!rateIn(newR)) return false;
    double dP = 0, dD = 0;
    array<int, 12> S{}; int nS = 0;
    if (clk >= 2) { nS = rateSet(&b, 1, S); dP = -localRateP(S, nS); } else dP = lnRateP1(newR) - lnRateP1(oldR);
    rates[b] = newR;
    if (clk >= 2) dP += localRateP(S, nS);
    int term = bTerm[b]; double nv = 0;
    if (useData && term >= 0) { nv = termLL(term); dD = nv - tll[term]; }
    if (log(rng.u()) < dP + beta * dD + log(c)) {
        lnRatePrior += dP; lnData += dD; sumRates += newR - oldR; if (useData && term >= 0) tll[term] = nv; return true;
    }
    rates[b] = oldR; return false;
}

bool Chain::moveMean() {
    if (K == 0) return false;
    double c = exp(tMean.val * (rng.u() - 0.5)), oldM = m, newM = m * c;
    if (newM < 1e-100 || newM > 1e100) return false;
    double nP = rateLnPriorGiven(rates, newM, sigma);
    double dP = nP - lnRatePrior;
    if (log(rng.u()) < dP + log(c)) { m = newM; uclnMu = log(m) - 0.5 * sigma * sigma; lnRatePrior = nP; return true; }
    return false;
}

bool Chain::moveSigma() {
    if (K == 0 || clk == 0) return false;
    double c = exp(tSigma.val * (rng.u() - 0.5)), oldS = sigma, newS = sigma * c;
    double nP = rateLnPriorGiven(rates, m, newS);
    double dP = nP - lnRatePrior;
    if (log(rng.u()) < dP + log(c)) { sigma = newS; uclnMu = log(m) - 0.5 * sigma * sigma; lnRatePrior = nP; return true; }
    return false;
}

bool Chain::moveJoint() {
    if (K == 0) return false;
    double c = exp(tJoint.val * (rng.u() - 0.5)), oldM = m, newM = m * c;
    if (newM < 1e-100 || newM > 1e100) return false;
    vector<double> old = rates;
    for (auto &r : rates) r *= c;
    for (double r : rates) if (!rateIn(r)) { rates = old; return false; }
    double nP = rateLnPriorGiven(rates, newM, sigma);
    double dP = nP - lnRatePrior, dD = 0; vector<double> nv;
    if (useData) { nv.resize(J); for (int j = 0; j < J; j++) { nv[j] = termLL(j); dD += nv[j] - tll[j]; } }
    double hast = (K + 1) * log(c);
    if (log(rng.u()) < dP + beta * dD + hast) {
        m = newM; uclnMu = log(m) - 0.5 * sigma * sigma; lnRatePrior = nP; lnData += dD; sumRates *= c; if (useData) tll = nv; return true;
    }
    rates = old; return false;
}

bool Chain::moveVector() {
    if (K == 0) return false;
    double c = exp(tVec.val * (rng.u() - 0.5));
    vector<double> old = rates;
    for (auto &r : rates) r *= c;
    for (double r : rates) if (!rateIn(r)) { rates = old; return false; }
    double nP = rateLnPriorGiven(rates, m, sigma);
    double dP = nP - lnRatePrior, dD = 0; vector<double> nv;
    if (useData) { nv.resize(J); for (int j = 0; j < J; j++) { nv[j] = termLL(j); dD += nv[j] - tll[j]; } }
    double hast = K * log(c);
    if (log(rng.u()) < dP + beta * dD + hast) { lnRatePrior = nP; lnData += dD; sumRates *= c; if (useData) tll = nv; return true; }
    rates = old; return false;
}

// ---- morphological clock (tip dating; TIP_DATING.md). Each move recomputes the morphology terms and the clock prior in full (O(KM)).
bool Chain::movePcRate() {           // --dna-pieces: one piece rate
    int v = rng.below(nNodes); double c = exp(tPR.val * (rng.u() - 0.5)), o = pr[v]; pr[v] = o * c;
    if (!rateIn(pr[v])) { pr[v] = o; return false; }
    double nL = pcLL(), nP = pcPrior(m);
    if (log(rng.u()) < beta * (nL - lnPc) + (nP - lnPcP) + log(c)) { lnPc = nL; lnPcP = nP; return true; }
    pr[v] = o; return false;
}
bool Chain::movePcMean() {           // --dna-pieces: the mean rate, piece rates fixed
    double c = exp(tPM.val * (rng.u() - 0.5)), nm = m * c; if (nm < 1e-100 || nm > 1e100) return false;
    double nP = pcPrior(nm);
    if (log(rng.u()) < (nP - lnPcP) + log(c)) { m = nm; lnPcP = nP; return true; }
    return false;
}
bool Chain::movePcJoint() {          // --dna-pieces: the mean and every piece rate scaled together
    double c = exp(tPJ.val * (rng.u() - 0.5)), nm = m * c; if (nm < 1e-100 || nm > 1e100) return false;
    vector<double> o = pr; for (auto &r : pr) r *= c; for (double r : pr) if (!rateIn(r)) { pr = o; return false; }
    double om = m; m = nm; double nL = pcLL(), nP = pcPrior(nm); m = om;
    if (log(rng.u()) < beta * (nL - lnPc) + (nP - lnPcP) + (pr.size() + 1.0) * log(c)) { m = nm; lnPc = nL; lnPcP = nP; return true; }
    pr = o; return false;
}

bool Chain::moveMorphRate() {        // one branch rate (relaxed clocks)
    if (!tipOn || mclk == 0 || KM == 0) return false;
    int b = mFree ? mk.post[rng.below((int)mk.post.size())] : rng.below(KM); double c = exp(tMRate.val * (rng.u() - 0.5)), oldR = mRates[b]; mRates[b] = oldR * c;
    if (!rateIn(mRates[b])) { mRates[b] = oldR; return false; }
    double nL = morphLLGiven(mRates, mM), nP = morphPriorGiven(mRates, mM, mS);
    if (log(rng.u()) < beta * (nL - lnMorph) + (nP - lnMorphP) + log(c)) { lnMorph = nL; lnMorphP = nP; mk.commit(); return true; }
    mRates[b] = oldR; return false;
}
bool Chain::moveMorphMean() {        // the strict rate, or the mean of the relaxed clock with the branch rates fixed
    if (!tipOn) return false;
    double c = exp(tMMean.val * (rng.u() - 0.5)), oldM = mM; mM = oldM * c;
    if (!rateIn(mM)) { mM = oldM; return false; }
    double oA = auxPrior(mRates, oldM, mS); vector<double> oR; if (mFree && mclk) { oR = mRates; drawAux(mRates, mM, mS); }   // auxiliary rates redrawn
    double nA = auxPrior(mRates, mM, mS);
    double nL = mclk == 0 ? morphLLGiven(mRates, mM) : lnMorph, nP = morphPriorGiven(mRates, mM, mS);
    if (log(rng.u()) < beta * (nL - lnMorph) + (nP - nA) - (lnMorphP - oA) + log(c)) { lnMorph = nL; lnMorphP = nP; if (mclk == 0) mk.commit(); return true; }
    mM = oldM; if (!oR.empty()) mRates = oR; return false;
}
bool Chain::moveMorphSigma() {       // the variance parameter of the relaxed clock
    if (!tipOn || mclk == 0) return false;
    double c = exp(tMSigma.val * (rng.u() - 0.5)), oldS = mS; mS = oldS * c;
    double oA = auxPrior(mRates, mM, oldS); vector<double> oR; if (mFree) { oR = mRates; drawAux(mRates, mM, mS); }   // auxiliary rates redrawn
    double nA = auxPrior(mRates, mM, mS), nP = morphPriorGiven(mRates, mM, mS);
    if (log(rng.u()) < (nP - nA) - (lnMorphP - oA) + log(c)) { lnMorphP = nP; return true; }
    mS = oldS; if (!oR.empty()) mRates = oR; return false;
}
bool Chain::moveMorphSigmaRates() {  // the variance and the branch rates together: v' = v c, log r' = log m + sqrt(c) (log r - log m)
    // (each rate keeps its place in the clock distribution, so the variance is not held by the rates; deterministic, with its Jacobian)
    if (!tipOn || mclk == 0) return false;
    double c = exp(tMSigR.val * (rng.u() - 0.5)), k = sqrt(c), oldS = mS, lm = log(mM); vector<double> oR = mRates;
    double oA = auxPrior(mRates, mM, oldS), lJ = log(c), sl = 0;
    auto shift = [&](int b) { double x = log(mRates[b]) - lm; sl += x; mRates[b] = exp(lm + k * x); };
    if (mFree) for (int b : mk.post) shift(b); else for (int b = 0; b < KM; b++) shift(b);
    int nb = mFree ? (int)mk.post.size() : KM; lJ += nb * log(k) + (k - 1.0) * sl;
    bool bad = false; for (double r : mRates) if (!rateIn(r)) bad = true;
    if (bad) { mRates = oR; return false; }
    mS = oldS * c; if (mFree) drawAux(mRates, mM, mS);   // auxiliary rates redrawn, their terms cancel
    double nA = auxPrior(mRates, mM, mS), nL = morphLLGiven(mRates, mM), nP = morphPriorGiven(mRates, mM, mS);
    if (log(rng.u()) < beta * (nL - lnMorph) + (nP - nA) - (lnMorphP - oA) + lJ) { lnMorph = nL; lnMorphP = nP; mk.commit(); return true; }
    mS = oldS; mRates = oR; return false;
}
bool Chain::moveMorphAux() {         // morph_free: Gibbs draw of the rates of the nodes that are not branches of the morphology tree
    if (!tipOn || mclk == 0 || !mFree) return false;
    drawAux(mRates, mM, mS); lnMorphP = morphPriorGiven(mRates, mM, mS); return true;
}
bool Chain::moveMorphJoint() {       // the mean and every branch rate of the relaxed clock scaled together
    if (!tipOn || mclk == 0) return false;
    double c = exp(tMJoint.val * (rng.u() - 0.5)), oldM = mM; vector<double> old = mRates;
    mM *= c; for (auto &r : mRates) r *= c;
    bool bad = !rateIn(mM); for (double r : mRates) if (!rateIn(r)) bad = true;
    if (bad) { mM = oldM; mRates = old; return false; }
    double nL = morphLLGiven(mRates, mM), nP = morphPriorGiven(mRates, mM, mS);
    if (log(rng.u()) < beta * (nL - lnMorph) + (nP - lnMorphP) + (KM + 1) * log(c)) { lnMorph = nL; lnMorphP = nP; mk.commit(); return true; }
    mM = oldM; mRates = old; return false;
}
bool Chain::moveMorphTime() {        // --morph-time: the log rate ratio (slide) or the shift time (slide, reflected in 0-1), alone, or with every rate scaled
    // so that the summed length of the branches at the mean rate stays the same (one factor c for the mean and the branch rates, Jacobian c^(number of rates))
    if (!tipOn || !mT) return false;
    int w = mT == 2 ? rng.below(2) : 0; bool comp = rng.u() < 0.5; lastMT = 2 * w + comp;
    auto tot = [&] { double t = 0; if (mFree) for (int b : mk.post) t += mbEff(b); else for (int b = 0; b < KM; b++) t += mbEff(b); return t; };
    double oK = mTk, oX = mTx, oM = mM, d = tMT[lastMT].val * (rng.u() - 0.5), lJ = 0, t0 = comp ? tot() : 1.0; vector<double> oR;
    if (w == 0) mTk += d; else { mTx += d; while (mTx < 0 || mTx > 1) mTx = mTx < 0 ? -mTx : 2 - mTx; }
    auto undo = [&] { mTk = oK; mTx = oX; mM = oM; if (!oR.empty()) mRates = oR; return false; };
    if (fabs(mTk) > 50) return undo();
    if (comp) { double c = t0 / tot(); if (!(c > 0) || !rateIn(mM * c)) return undo(); mM *= c; lJ = log(c);
        if (mclk) { oR = mRates; bool bad = false; for (auto &r : mRates) { r *= c; if (!rateIn(r)) bad = true; } if (bad) return undo(); lJ *= KM + 1.0; } }
    double nL = morphLLGiven(mRates, mM), nP = morphPriorGiven(mRates, mM, mS);
    if (log(rng.u()) < beta * (nL - lnMorph) + (nP - lnMorphP) + lJ) { lnMorph = nL; lnMorphP = nP; mk.commit(); return true; }
    return undo();
}
bool Chain::moveMorphAlpha() {       // gamma shape of the rates across morphological characters (exact likelihood only)
    if (!tipOn || !mk.on) return false;
    double c = exp(tMAlpha.val * (rng.u() - 0.5)), oldA = mA; mA = oldA * c;
    if (mA < 1e-3 || mA > 1e3) { mA = oldA; return false; }
    double nL = useData ? mkLL(mRates, mM, mA) : 0.0, nP = morphPriorGiven(mRates, mM, mS);
    if (log(rng.u()) < beta * (nL - lnMorph) + (nP - lnMorphP) + log(c)) { lnMorph = nL; lnMorphP = nP; mk.commit(); return true; }
    mA = oldA; return false;
}

bool Chain::moveFBDScale(int which) {
    // scale one free rate: lambda_j, mu_j or psi_j of interval j (or the shared value of a rate that does not vary across intervals)
    int j = 0, nf = nFree(which); if (nf > 1) j = rng.below(nf);
    lastInt = j;
    Tune &t = tuneFor(which, j);
    vector<double> &V = rateVec(which);
    double c = exp(t.val * (rng.u() - 0.5)), oldV = V[j], newV = oldV * c;
    double dH = -10.0 * (newV - oldV);
    if (nf == nInt) V[j] = newV; else for (auto &x_ : V) x_ = newV;
    if (diffOn) dH = lnHyperFull() - lnHyper;   // the diffusion prior links neighbouring intervals
    Pn.set(lamV, muV, psiV, rho);
    double nF = lnFBDFull(Pn);
    if (log(rng.u()) < betaF * (nF - lnFBD) + dH + log(c)) { swap(P, Pn); lnFBD = nF; lnHyper += dH; return true; }
    if (nf == nInt) V[j] = oldV; else for (auto &x_ : V) x_ = oldV;
    return false;
}

bool Chain::moveUpDown() {
    // lambda and mu of interval j scaled by the same factor (a shared lambda or mu is scaled as a whole)
    int j = 0, nu = nUD(); if (nu > 1) j = rng.below(nu);
    lastInt = j;
    double c = exp(tuneFor(3, j).val * (rng.u() - 0.5));
    vector<double> oL = lamV, oM = muV; double dH = 0;
    if (nShift == 0) { double nLam = lamV[0] * c, nMu = muV[0] * c; dH = -10.0 * (nLam - oL[0]) - 10.0 * (nMu - oM[0]); lamV[0] = nLam; muV[0] = nMu; } // same operations as the constant-rate code
    else {
    if (nFree(0) == nInt) { dH += -10.0 * (lamV[j] * c - lamV[j]); lamV[j] *= c; } else { dH += -10.0 * (lamV[0] * c - lamV[0]); double v = lamV[0] * c; for (auto &x_ : lamV) x_ = v; }
    if (nFree(1) == nInt) { dH += -10.0 * (muV[j] * c - muV[j]); muV[j] *= c; } else { dH += -10.0 * (muV[0] * c - muV[0]); double v = muV[0] * c; for (auto &x_ : muV) x_ = v; }
    }
    if (diffOn) dH = lnHyperFull() - lnHyper;
    Pn.set(lamV, muV, psiV, rho);
    double nF = lnFBDFull(Pn);
    if (log(rng.u()) < betaF * (nF - lnFBD) + dH + 2.0 * log(c)) { swap(P, Pn); lnFBD = nF; lnHyper += dH; return true; }
    lamV = oL; muV = oM; return false;
}

bool Chain::moveDiffHyper() {
    // one hyperparameter of the rate diffusion: sigma_w (scale move) or alpha_w (slide move), in one of two ways (chosen at random).
    // (a) Rates fixed: only the prior of the rates changes.
    // (b) Standardized steps fixed: with z_i = (ln V[i] - ln V[i+1] - alpha dt_i) / (sigma sqrt(dt_i)) held constant, the whole path is
    //     rebuilt from the oldest interval under the new sigma or alpha (the "non-centered" move of hierarchical models). When sigma
    //     is small the rates sit on the drift line and (a) alone cannot change sigma; (b) moves sigma and the rates together.
    //     In (sigma, alpha, z) coordinates the density is the one in rate coordinates times prod V[i] sigma sqrt(dt_i), so the
    //     acceptance ratio gets sum (ln V'[i] - ln V[i]) and, for a sigma scaled by c, (nInt - 1) ln c, plus ln c for the scale proposal.
    int cand[4], nc = 0; for (int w = 0; w < 2; w++) if (diffW[w]) { if (!diffFixSig) cand[nc++] = w; if (diffDriftSd > 0) cand[nc++] = 2 + w; }
    if (nc == 0) return false;
    int q = cand[rng.below(nc)], w = q % 2; bool keepZ = rng.u() < 0.5; lastDiff = keepZ ? 6 + q : q;
    double &x = q < 2 ? dSig[w] : dAlp[w], old = x, hast = 0, c = 1.0;
    const Tune &tn = tDiff[lastDiff];
    if (q < 2) { c = exp(tn.val * (rng.u() - 0.5)); x = old * c; hast = log(c); if (!(x > 1e-8 && x < 1e4)) { x = old; return false; } }
    else x = old + tn.val * (rng.u() - 0.5);
    if (!keepZ) {
        double dH = lnHyperFull() - lnHyper;
        if (log(rng.u()) < dH + hast) { lnHyper += dH; return true; }
        x = old; return false;
    }
    vector<double> &V = rateVec(w); vector<double> oV = V; double sumJ = 0; bool ok = true;
    for (int i = nInt - 2; i >= 0; i--) {
        double oldAl = q < 2 ? dAlp[w] : old, newAl = dAlp[w];
        double step = log(oV[i]) - log(oV[i + 1]) - oldAl * diffDt[i];          // sigma sqrt(dt) z_i under the old values
        V[i] = exp(log(V[i + 1]) + newAl * diffDt[i] + c * step);
        if (!(V[i] > 1e-100 && V[i] < 1e100)) { ok = false; break; }
        sumJ += log(V[i]) - log(oV[i]);
    }
    if (ok) {
        double dH = lnHyperFull() - lnHyper;
        Pn.set(lamV, muV, psiV, rho);
        double nF = lnFBDFull(Pn);
        if (log(rng.u()) < betaF * (nF - lnFBD) + dH + sumJ + hast * nInt) { swap(P, Pn); lnFBD = nF; lnHyper += dH; return true; }
    }
    V = oV; x = old; return false;
}

bool Chain::moveDiffPath() {
    // every interval value of one diffusing rate scaled by the same factor: moves the whole path without changing its steps
    int cand[2], nc = 0; for (int w = 0; w < 2; w++) if (diffW[w]) cand[nc++] = w;
    int w = cand[rng.below(nc)]; lastDiff = 4 + w;
    vector<double> &V = rateVec(w); vector<double> old = V;
    double c = exp(tDiff[4 + w].val * (rng.u() - 0.5));
    for (auto &x_ : V) x_ *= c;
    double dH = lnHyperFull() - lnHyper;
    Pn.set(lamV, muV, psiV, rho);
    double nF = lnFBDFull(Pn);
    if (log(rng.u()) < betaF * (nF - lnFBD) + dH + nInt * log(c)) { swap(P, Pn); lnFBD = nF; lnHyper += dH; return true; }
    V = old; return false;
}

// ---- time-scale moves (--timescale-move; off by default, so default runs are unchanged) ----------------------------------------
// When few, wide calibrations hold the time scale, the posterior is long and thin along one direction: all node ages larger by a
// factor c and all rates smaller by c leave every rate x time (the phylogram terms) unchanged. Single-node moves cannot follow it.
// timescale_tree changes the unit of time of the whole model at once:
//   free node ages a_i -> c a_i (every internal node that is not the parent of a sampled ancestor; the origin in origin mode),
//   branch rates r_b -> r_b / c (all K), mean rate m -> m / c,
//   lambda, mu, psi -> / c (constant-rate FBD only; with rate shifts or --fix-fbd they are not changed),
//   clock hyperparameter: igr variance v -> c v, acln sigma -> sigma / sqrt(c) (so that v / t and sigma^2 t keep their values);
//   exp, ln, gam: unchanged (their rate prior has no time in it).
// Fossil ages (in their windows), sampled-ancestor nodes and extant tips (age 0) are not changed. The proposal is rejected when any
// node would fall below a child (a fossil age is crossed), a node bound or the root (origin) prior support is left, or a rate leaves
// its support. log c = lambda (u - 1/2), u ~ U(0,1), is symmetric; the reverse move uses 1/c. The map is linear in each scaled
// variable, so the Jacobian is the product of the factors:
//   ln Hastings = (nA - K - 1 - nF + h) ln c,   nA = node ages scaled (+ origin), K + 1 = branch rates and the mean rate,
//   nF = 3 when lambda, mu, psi are scaled (else 0), h = +1 (igr), -1/2 (acln), 0 (other clocks).
// timescale_clade does the same inside one clade: pick an extant internal node v (not the root in root mode); every free node age at
// or below v -> c a, the rates of the extant branches inside the clade -> r / c, and the branch above v keeps its rate x time:
// r -> r t_old / t_new (as node_slide_coupled). Mean rate, hyperparameter and FBD rates are not changed.
//   ln Hastings = (nA - k) ln c + ln(t_old / t_new),   k = extant branches inside the clade.
// Both moves recompute every density from scratch (O(number of nodes)). Derivation and checks: VALIDATION.md, tests 2f and 3c.
bool Chain::scaleAges(int top_, double c, vector<pair<int, double>> &saved) {
    // scales the free ages of the subtree of top_ (top_ included); returns false if an order, fossil or node bound is broken
    saved.clear(); vector<int> st{top_}, in; bool ok = true;
    while (!st.empty()) { int v = st.back(); st.pop_back(); if (v < N) continue; st.push_back(c0[v]); st.push_back(c1[v]); in.push_back(v);
        if (isSAParent(v)) continue; saved.emplace_back(v, age[v]); age[v] *= c;
        if (calLo[v] >= 0 && (age[v] < calLo[v] || age[v] > calHi[v])) ok = false; }
    if (!ok) return false;
    for (int v : in) for (int ch : {c0[v], c1[v]}) {   // every internal node of the clade above its children (a sampled ancestor sits at its parent's age)
        if (ch < N && sa[ch]) continue;
        if (!(age[ch] < age[v])) return false; }
    return true;
}

bool Chain::moveTimeScale() {
    double lc = tTS.val * (rng.u() - 0.5), c = exp(lc), ci = 1.0 / c;
    vector<pair<int, double>> saved; double oldOrigin = origin;
    auto undoAges = [&]() { for (auto &q : saved) age[q.first] = q.second; origin = oldOrigin; };
    bool ok = scaleAges(root, c, saved);
    if (ok && useOrigin) { origin *= c; ok = origin > age[root]; }
    double nRoot = useOrigin ? originPrior.ln(origin) : rootPrior.ln(age[root]);
    if (!ok || !isfinite(nRoot)) { undoAges(); return false; }
    double logJ = (double)(saved.size() + (useOrigin ? 1 : 0)) * lc;
    double newM = m, newS = sigma; vector<double> oldR;
    if (hasClock) {
        newM = m * ci; if (newM < 1e-100 || newM > 1e100) { undoAges(); return false; }
        if (clk == 3) newS = sigma * c; else if (clk == 4) newS = sigma / sqrt(c);
        oldR = rates; for (auto &r : rates) r *= ci;
        for (double r : rates) if (!rateIn(r)) { rates = oldR; undoAges(); return false; }
        logJ -= (K + 1) * lc; if (clk == 3) logJ += lc; else if (clk == 4) logJ -= 0.5 * lc;
    }
    bool fbdR = !opt.fixFbd && nShift == 0; double oL = lamV[0], oM = muV[0], oP = psiV[0], dH = 0, nF;
    if (fbdR) { lamV[0] *= ci; muV[0] *= ci; psiV[0] *= ci; logJ -= 3.0 * lc; dH = lnHyperFull() - lnHyper; Pn.set(lamV, muV, psiV, rho); nF = lnFBDFull(Pn); }
    else nF = lnFBDFull(P);
    double nP = hasClock ? rateLnPriorGiven(rates, newM, newS) : lnRatePrior, dD = 0; vector<double> nv;
    if (useData) { nv.resize(J); for (int j = 0; j < J; j++) { nv[j] = termLL(j); dD += nv[j] - tll[j]; } }
    // tip dating: the morphological clock is rescaled with the time scale (mean rate and branch rates / c; igr variance x c)
    double oMM = mM, oMS = mS, dM = 0; vector<double> oMR;
    if (tipOn) {
        mM *= ci; if (mclk) { oMR = mRates; for (auto &r : mRates) r *= ci; } if (mclk == 2) mS *= c;
        logJ -= (mclk ? KM + 1 : 1) * lc; if (mclk == 2) logJ += lc;
        bool bad = !rateIn(mM); for (double r : mRates) if (mclk && !rateIn(r)) bad = true;
        if (bad) { mM = oMM; mS = oMS; if (mclk) mRates = oMR; undoAges(); if (hasClock) rates = oldR; if (fbdR) { lamV[0] = oL; muV[0] = oM; psiV[0] = oP; } return false; }
        dM = dMorph();
    }
    if (log(rng.u()) < betaF * (nF - lnFBD) + beta * dD + (nP - lnRatePrior) + (nRoot - lnRoot) + dH + logJ + dM) {
        lnFBD = nF; lnData += dD; if (useData) tll = nv; lnRatePrior = nP; lnRoot = nRoot; lnHyper += dH; commitMorph();
        if (fbdR) swap(P, Pn);
        if (hasClock) { m = newM; sigma = newS; uclnMu = log(m) - 0.5 * sigma * sigma; sumRates *= ci; }
        return true;
    }
    undoAges(); if (hasClock) rates = oldR; if (fbdR) { lamV[0] = oL; muV[0] = oM; psiV[0] = oP; }
    if (tipOn) { mM = oMM; mS = oMS; if (mclk) mRates = oMR; }
    return false;
}

bool Chain::moveCladeScale() {
    int v = extNode[rng.below((int)extNode.size())];
    if (v == root && !useOrigin) return false;
    double lc = tCS.val * (rng.u() - 0.5), c = exp(lc), ci = 1.0 / c, oldV = age[v];
    vector<pair<int, double>> saved;
    auto undoAges = [&]() { for (auto &q : saved) age[q.first] = q.second; };
    if (!scaleAges(v, c, saved) || !(age[v] < top(v))) { undoAges(); return false; }
    double logJ = (double)saved.size() * lc; vector<pair<int, double>> oldR;
    if (hasClock) {
        for (auto &q : saved) { int u = q.first; if (!isExtInt[u]) continue;
            for (int i = 0; i < nNodeBranches[u]; i++) { int b = nodeBranches[u][i]; if (bpar[b] != u) continue;
                oldR.emplace_back(b, rates[b]); rates[b] *= ci; logJ -= lc; } }
        int b0 = brAbove[v];
        if (b0 >= 0) { double tO = age[bpar[b0]] - oldV, tN = age[bpar[b0]] - age[v];
            oldR.emplace_back(b0, rates[b0]); rates[b0] *= tO / tN; logJ += log(tO / tN); }
        bool bad = false; for (auto &q : oldR) if (!rateIn(rates[q.first])) bad = true;
        if (bad) { for (auto it = oldR.rbegin(); it != oldR.rend(); ++it) rates[it->first] = it->second; undoAges(); return false; }
    }
    double nF = lnFBDFull(P), nP = hasClock ? rateLnPrior() : lnRatePrior, dD = 0; vector<double> nv;
    if (useData) { nv.resize(J); for (int j = 0; j < J; j++) { nv[j] = termLL(j); dD += nv[j] - tll[j]; } }
    double dM = dMorph();
    if (log(rng.u()) < betaF * (nF - lnFBD) + beta * dD + (nP - lnRatePrior) + logJ + dM) {
        lnFBD = nF; lnData += dD; if (useData) tll = nv; lnRatePrior = nP; commitMorph();
        for (auto &q : oldR) sumRates += rates[q.first] - q.second;
        return true;
    }
    for (auto it = oldR.rbegin(); it != oldR.rend(); ++it) rates[it->first] = it->second;
    undoAges(); return false;
}

bool Chain::moveShift() {
    // one estimated shift time: uniform in its allowed range (its window, between its neighbours), or a sliding window inside that range.
    // Both proposals are symmetric (the range does not depend on the time moved) and the prior is flat on the range: accept on the FBD ratio.
    if (nEst == 0) return false;
    int k = estIdx[rng.below(nEst)]; lastShift = k;
    double lo = shLo[k], hi = shHi[k];
    if (k > 0) lo = max(lo, shiftT[k - 1]);
    if (k + 1 < nShift) hi = min(hi, shiftT[k + 1]);
    if (!(hi > lo)) return false;
    double oldT = shiftT[k], newT;
    lastShiftSlide = rng.u() < 0.5;
    if (lastShiftSlide) newT = oldT + (rng.u() - 0.5) * tSh[k].val; else newT = lo + rng.u() * (hi - lo);
    if (!(newT > lo && newT < hi)) return false;
    Pn.T[k] = newT; Pn.set(lamV, muV, psiV, rho);
    double nF = lnFBDFull(Pn);
    bool ok = log(rng.u()) < betaF * (nF - lnFBD);
    if (ok) { swap(P, Pn); shiftT[k] = newT; lnFBD = nF; }
    Pn.T = P.T;
    return ok;
}

// ---- data-guided shift proposals ----------------------------------------------------------------------------------------------
// On a large tree the FBD density of a shift time is very peaked and multimodal (it jumps where the time crosses a node or fossil age,
// and the rates of the two intervals are tuned to the current time), so single-time random-walk and uniform proposals with the rates
// held fixed stay in one mode. The two moves below propose from an approximation instead and correct for it exactly (Metropolis-
// Hastings): the psi part of the FBD density of an interval [a, b) is about psi^n exp(-psi L), with n the fossils dated in [a, b) and
// L the lineage time of the sampled tree in [a, b). With the Exp(10) prior and the power beta on the FBD density (1 outside the
// stepping-stone) psi integrates out to G(n, L) = Gamma(beta n + 1) / (beta L + 10)^(beta n + 1), the guide for a time, and psi given
// the time is about Gamma(beta n + 1, rate beta L + 10), the psi proposal. The tree is fixed during the move, so the guide is the same
// function for the forward and the reverse proposal; a uniform component (10%) keeps every time reachable.
void Chain::buildExposure() {
    // events: +1 at the young end and -1 at the old end of every branch of positive length; the events of one node are summed first
    // (each node is one time), so only the node ages are sorted. The arrays are the same as from sorting all branch ends.
    evW.assign(nNodes + 1, 0.0); evHas.assign(nNodes + 1, 0);
    for (int v = 0; v < nNodes; v++) {
        double lo_ = age[v], hi_; int up;
        if (v == root) { if (!useOrigin) continue; hi_ = origin; up = nNodes; } else { hi_ = age[par[v]]; up = par[v]; }
        if (hi_ > lo_) { evW[v] += 1.0; evHas[v] = 1; evW[up] -= 1.0; evHas[up] = 1; }
    }
    evBuf.clear();
    for (int v = 0; v < nNodes; v++) if (evHas[v]) evBuf.push_back({age[v], evW[v]});
    if (evHas[nNodes]) evBuf.push_back({origin, evW[nNodes]});
    sort(evBuf.begin(), evBuf.end());
    exA.assign(1, 0.0); exC.assign(1, 0.0); exN.assign(1, 0.0);
    for (auto &e : evBuf) {
        if (e.first > exA.back()) { exC.push_back(exC.back() + exN.back() * (e.first - exA.back())); exA.push_back(e.first); exN.push_back(exN.back()); }
        exN.back() += e.second;
    }
    foA.clear(); for (int f = n; f < N; f++) foA.push_back(age[f]); sort(foA.begin(), foA.end());
}
double Chain::expo(double t) const {
    if (!isfinite(t)) return exC.back();
    if (t <= exA[0]) return 0.0;
    size_t i = upper_bound(exA.begin(), exA.end(), t) - exA.begin() - 1;
    return exC[i] + exN[i] * (t - exA[i]);
}
int Chain::fosBelow(double t) const { return isfinite(t) ? int(lower_bound(foA.begin(), foA.end(), t) - foA.begin()) : (int)foA.size(); }
double Chain::scoreInt(double a, double b) const {
    return scoreCnt(fosBelow(b) - fosBelow(a), expo(b) - expo(a));
}
double Chain::lnQpsi(double a, double b, double p) const {
    double sh = betaF * (fosBelow(b) - fosBelow(a)) + 1.0, r = betaF * (expo(b) - expo(a)) + 10.0;
    return sh * log(r) - lgamma(sh) + (sh - 1.0) * log(p) - r * p;
}
double Chain::drawPsi(double a, double b) {
    double sh = betaF * (fosBelow(b) - fosBelow(a)) + 1.0, r = betaF * (expo(b) - expo(a)) + 10.0;
    return rng.gamma1(sh) / r;
}
// piecewise-constant proposal on [lo, hi]: segments bp[j]..bp[j+1] with log weight lw[j] (segment length x guide at its midpoint),
// mixed 90:10 with the uniform density
static const double SEG_UNIF = 0.1;
double Chain::lnSegQ(const vector<double> &bp, const vector<double> &ew, double lwSum, double t, double lo, double hi) const {
    size_t j = upper_bound(bp.begin(), bp.end(), t) - bp.begin(); j = j == 0 ? 0 : j - 1; if (j >= ew.size()) j = ew.size() - 1;
    return log((1.0 - SEG_UNIF) * ew[j] / lwSum / (bp[j + 1] - bp[j]) + SEG_UNIF / (hi - lo));
}
double Chain::drawSeg(const vector<double> &bp, const vector<double> &ew, double lwSum, double lo, double hi) {
    if (rng.u() < SEG_UNIF) return lo + rng.u() * (hi - lo);
    double r = rng.u() * lwSum, c = 0; size_t j = 0;
    for (; j + 1 < ew.size(); j++) { c += ew[j]; if (r < c) break; }
    return bp[j] + rng.u() * (bp[j + 1] - bp[j]);
}
// segment breakpoints: every branch end and fossil age strictly inside (lo, hi), plus the extra cut points, plus lo and hi
static void breakpoints(const vector<double> &exA, const vector<double> &foA, const vector<double> &extra, double lo, double hi, vector<double> &bp) {
    // both arrays are sorted: merge their points strictly inside (lo, hi); same set as sorting all of them
    auto a0 = upper_bound(exA.begin(), exA.end(), lo), a1 = lower_bound(a0, exA.end(), hi);
    auto f0 = upper_bound(foA.begin(), foA.end(), lo), f1 = lower_bound(f0, foA.end(), hi);
    bp.clear(); bp.reserve((a1 - a0) + (f1 - f0) + extra.size() + 2); bp.push_back(lo);
    merge(a0, a1, f0, f1, back_inserter(bp));
    bool more = false; for (double x : extra) if (x > lo && x < hi) { bp.push_back(x); more = true; }
    bp.push_back(hi);
    if (more) sort(bp.begin(), bp.end());
    bp.erase(unique(bp.begin(), bp.end()), bp.end());
}

bool Chain::moveShiftData() {
    // one estimated time T_k, proposed from the guide inside its allowed range (window, neighbours); with probability 1/2 the psi of
    // its two intervals is also proposed from Gamma(beta n + 1, beta L + 10) given the new time (only when psi varies and is free)
    if (nEst == 0) return false;
    int k = estIdx[rng.below(nEst)]; lastShift = k;
    double lo = shLo[k], hi = shHi[k];
    if (k > 0) lo = max(lo, shiftT[k - 1]);
    if (k + 1 < nShift) hi = min(hi, shiftT[k + 1]);
    if (!(hi > lo)) return false;
    double A_ = k > 0 ? shiftT[k - 1] : 0.0, B_ = k + 1 < nShift ? shiftT[k + 1] : INFINITY;
    buildExposure();
    vector<double> bp; breakpoints(exA, foA, {}, lo, hi, bp);
    vector<double> lw(bp.size() - 1); double lwMax = -INFINITY;
    {   // segment midpoints increase, so fossil counts and exposures are read by moving pointers (same values as fosBelow and expo)
        const int fA = fosBelow(A_), fB = fosBelow(B_); const double eA = expo(A_), eB = expo(B_);
        size_t pf = 0, pe = 0; const size_t nf = foA.size(), ne = exA.size();
        for (size_t j = 0; j + 1 < bp.size(); j++) {
            double mid = 0.5 * (bp[j] + bp[j + 1]);
            while (pf < nf && foA[pf] < mid) pf++;
            double em; if (mid <= exA[0]) em = 0.0; else { while (pe + 1 < ne && exA[pe + 1] <= mid) pe++; em = exC[pe] + exN[pe] * (mid - exA[pe]); }
            lw[j] = log(bp[j + 1] - bp[j]) + scoreCnt((int)pf - fA, em - eA) + scoreCnt(fB - (int)pf, eB - em); lwMax = max(lwMax, lw[j]);
        }
    }
    vector<double> ew(lw.size()); double lwSum = 0; for (size_t j = 0; j < lw.size(); j++) { ew[j] = exp(lw[j] - lwMax); lwSum += ew[j]; }
    double oldT = shiftT[k], newT = drawSeg(bp, ew, lwSum, lo, hi);
    if (!(newT > lo && newT < hi)) return false;
    double lq = lnSegQ(bp, ew, lwSum, oldT, lo, hi) - lnSegQ(bp, ew, lwSum, newT, lo, hi), dH = 0;
    bool rp = redrawPsi() && rng.u() < 0.5;
    double o0 = psiV[k], o1 = psiV[k + 1];
    if (rp) {
        double n0 = drawPsi(A_, newT), n1 = drawPsi(newT, B_);
        lq += lnQpsi(A_, oldT, o0) + lnQpsi(oldT, B_, o1) - lnQpsi(A_, newT, n0) - lnQpsi(newT, B_, n1);
        dH = -10.0 * (n0 + n1 - o0 - o1); psiV[k] = n0; psiV[k + 1] = n1;
    }
    Pn.T[k] = newT; Pn.set(lamV, muV, psiV, rho);
    double nF = lnFBDFull(Pn);
    bool ok = log(rng.u()) < betaF * (nF - lnFBD) + dH + lq;
    if (ok) { swap(P, Pn); shiftT[k] = newT; lnFBD = nF; lnHyper += dH; }
    else { psiV[k] = o0; psiV[k + 1] = o1; }
    Pn.T = P.T;
    return ok;
}

bool Chain::moveRelocate() {
    // free:K (K >= 2): remove one time T_k (its two intervals merge and keep the younger interval's rates; the older interval's rates
    // are carried) and insert a time anywhere on the window, proposed from the guide (gain of splitting the interval it falls in);
    // the interval it splits keeps its rates for the younger part and the carried rates go to the older part. The rates are permuted,
    // not changed, so the move is its own reverse with Jacobian 1. With probability 1/2 the psi of the intervals next to the new
    // time and of the interval holding the old time is also proposed from its Gamma guide (reverse: the same intervals of the old state).
    if (estMode != 2 || nShift < 2) return false;
    const int Kk = nShift; int k = rng.below(Kk); lastShift = k;
    const double wLo = shLo[0], wHi = shHi[0];
    vector<double> S; for (int i = 0; i < Kk; i++) if (i != k) S.push_back(shiftT[i]);
    auto bnd = [](const vector<double> &T, int i, double &a, double &b) { a = i > 0 ? T[i - 1] : 0.0; b = i < (int)T.size() ? T[i] : INFINITY; };
    auto intOf = [](const vector<double> &T, double t) { int i = 0; while (i < (int)T.size() && t >= T[i]) i++; return i; };
    buildExposure();
    vector<double> bp; breakpoints(exA, foA, S, wLo, wHi, bp);
    vector<double> lw(bp.size() - 1); double lwMax = -INFINITY;
    for (size_t j = 0; j + 1 < bp.size(); j++) {
        double mid = 0.5 * (bp[j] + bp[j + 1]), a, b; bnd(S, intOf(S, mid), a, b);
        lw[j] = log(bp[j + 1] - bp[j]) + scoreInt(a, mid) + scoreInt(mid, b) - scoreInt(a, b); lwMax = max(lwMax, lw[j]);
    }
    vector<double> ew(lw.size()); double lwSum = 0; for (size_t j = 0; j < lw.size(); j++) { ew[j] = exp(lw[j] - lwMax); lwSum += ew[j]; }
    double oldT = shiftT[k], newT = drawSeg(bp, ew, lwSum, wLo, wHi);
    if (!(newT > wLo && newT < wHi)) return false;
    for (double x : S) if (x == newT) return false;
    double lq = lnSegQ(bp, ew, lwSum, oldT, wLo, wHi) - lnSegQ(bp, ew, lwSum, newT, wLo, wHi);
    int jn = intOf(S, newT);
    vector<double> T2 = S; T2.insert(T2.begin() + jn, newT);
    vector<double> oL = lamV, oM = muV, oP = psiV;
    for (int w = 0; w < 3; w++) { vector<double> &V = rateVec(w); double c = V[k + 1]; V.erase(V.begin() + k + 1); V.insert(V.begin() + jn + 1, c); }
    double dH = 0;
    if (redrawPsi() && rng.u() < 0.5) {
        vector<int> nu = {jn, jn + 1, intOf(T2, oldT)}, ol = {k, k + 1, intOf(shiftT, newT)};
        sort(nu.begin(), nu.end()); nu.erase(unique(nu.begin(), nu.end()), nu.end());
        sort(ol.begin(), ol.end()); ol.erase(unique(ol.begin(), ol.end()), ol.end());
        for (int i : ol) { double a, b; bnd(shiftT, i, a, b); lq += lnQpsi(a, b, oP[i]); }
        for (int i : nu) { double a, b; bnd(T2, i, a, b); double p = drawPsi(a, b); lq -= lnQpsi(a, b, p); psiV[i] = p; }
        // the psi values not redrawn are a permutation of the old ones, so the prior changes only through the redrawn ones; the
        // redrawn sets have the same size (both are {the two intervals at the moved time} + {the interval holding the other time})
        double sOld = 0, sNew = 0; for (int i = 0; i <= Kk; i++) { sOld += oP[i]; sNew += psiV[i]; } dH = -10.0 * (sNew - sOld);
    }
    Pn.T = T2; Pn.set(lamV, muV, psiV, rho);
    double nF = lnFBDFull(Pn);
    bool ok = log(rng.u()) < betaF * (nF - lnFBD) + dH + lq;
    if (ok) { swap(P, Pn); shiftT = T2; lnFBD = nF; lnHyper += dH; }
    else { lamV = oL; muV = oM; psiV = oP; }
    Pn.T = P.T;
    return ok;
}

// rate-shift specification: "" (none); fixed ages "T1,T2,..."; windows "lo:hi,..." (a time estimated in each, plain numbers stay fixed);
// "free:K" (K ordered times on --shift-window lo,hi, default 0 to the oldest fossil's minimum age); "mass-extinctions" (preset ages).
void Chain::parseShifts(const string &spec0, const vector<double> &inputT) {
    string spec = spec0; replace(spec.begin(), spec.end(), ',', ' ');
    vector<string> tk; { istringstream ls(spec); string t; while (ls >> t) tk.push_back(t); }
    shiftT.clear(); shLo.clear(); shHi.clear(); estMode = 0; estIdx.clear(); nEst = 0; lnShiftPrior = 0.0;
    if (tk.empty()) return;
    double wLo = 0.0, wHi = 0.0; for (int f = n; f < N; f++) wHi = max(wHi, winMin[f]);
    if (!opt.shiftWindow.empty()) { string w = opt.shiftWindow; replace(w.begin(), w.end(), ',', ' '); istringstream ls(w); if (!(ls >> wLo >> wHi)) die("--shift-window: give lo,hi"); }
    if (tk.size() == 1 && tk[0].rfind("free:", 0) == 0) {
        int K_ = atoi(tk[0].c_str() + 5); if (K_ < 1) die("--rate-shifts free:K needs K >= 1");
        if (!(wHi > wLo) || wLo < 0) die("shift-time window: need 0 <= lo < hi (--shift-window lo,hi; default 0 to the oldest fossil's minimum age)");
        estMode = 2; shLo.assign(K_, wLo); shHi.assign(K_, wHi);
        bool useIn = (int)inputT.size() == K_;
        for (int k = 0; k < K_ && useIn; k++) if (!(inputT[k] > wLo && inputT[k] < wHi) || (k && !(inputT[k] > inputT[k - 1]))) useIn = false;
        for (int k = 0; k < K_; k++) shiftT.push_back(useIn ? inputT[k] : wLo + (k + 1) * (wHi - wLo) / (K_ + 1));
        lnShiftPrior = lgamma(K_ + 1.0) - K_ * log(wHi - wLo);
    } else if (tk.size() == 1 && tk[0].rfind("grid:", 0) == 0) {
        // K fixed, equally spaced times: lo + k (hi - lo) / K, k = 1..K (K + 1 intervals; the oldest starts at hi)
        int K_ = atoi(tk[0].c_str() + 5); if (K_ < 1) die("--rate-shifts grid:K needs K >= 1");
        if (!(wHi > wLo) || wLo < 0) die("shift-time window: need 0 <= lo < hi (--shift-window lo,hi; default 0 to the oldest fossil's minimum age)");
        for (int k = 1; k <= K_; k++) { double t = wLo + k * (wHi - wLo) / K_; shiftT.push_back(t); shLo.push_back(t); shHi.push_back(t); }
    } else if (tk.size() == 1 && tk[0] == "mass-extinctions") {
        // ages (Ma, ICS chart): K-Pg 66.0, end-Triassic 201.4, end-Permian 251.902, end-Devonian (Hangenberg) 358.9,
        // Late Devonian (Frasnian-Famennian) 371.1, end-Ordovician 443.8. Kept: the ones younger than the oldest fossil's minimum age (or --shift-window hi).
        const double pre[] = {66.0, 201.4, 251.902, 358.9, 371.1, 443.8};
        for (double t : pre) if (t > wLo && t < wHi) { shiftT.push_back(t); shLo.push_back(t); shHi.push_back(t); }
        if (shiftT.empty()) die("mass-extinctions: no preset age inside the shift window");
    } else {
        for (size_t i = 0; i < tk.size(); i++) {
            size_t c = tk[i].find(':');
            if (c == string::npos) { double d = stod(tk[i]); shLo.push_back(d); shHi.push_back(d); }
            else { double a = stod(tk[i].substr(0, c)), b = stod(tk[i].substr(c + 1)); if (!(b > a)) die("rate shift window " + tk[i] + ": need lo < hi"); shLo.push_back(a); shHi.push_back(b); estMode = 1; }
        }
        for (size_t i = 0; i < shLo.size(); i++) {
            if (!(shLo[i] > 0) || !isfinite(shHi[i])) die("rate shift times must be positive");
            if (i && !(shLo[i] > shHi[i - 1])) die(estMode ? "rate shift windows must not overlap and must increase" : "rate shift times must be strictly increasing");
        }
        bool useIn = inputT.size() == shLo.size();
        for (size_t i = 0; i < shLo.size(); i++) {
            if (shHi[i] == shLo[i]) shiftT.push_back(shLo[i]);
            else { bool in_ = useIn && inputT[i] > shLo[i] && inputT[i] < shHi[i]; shiftT.push_back(in_ ? inputT[i] : 0.5 * (shLo[i] + shHi[i])); lnShiftPrior -= log(shHi[i] - shLo[i]); }
        }
    }
    for (int k = 0; k < (int)shiftT.size(); k++) if (shHi[k] > shLo[k]) estIdx.push_back(k);
    nEst = (int)estIdx.size();
}

void Chain::setupMoves() {
    weights.assign(N_MOVES, 0.0);
    double ni = N - 1, nf = mF, ne = (double)extNode.size();
    weights[M_NODE] = ni;
    if (hasClock) weights[M_COUPLED] = ne;
    if (opt.pairMove && hasClock && ne > 2) weights[M_PAIR] = ne / 2;   // node_pair_coupled, off by default (--pair-move)
    weights[M_FOSAGE] = nf;
    weights[M_REGRAFT_L] = nf;
    weights[M_REGRAFT_G] = 2.0 * nf;
    weights[M_COLLEXP] = max(1.0, nf / 2.0);
    if (!useOrigin) { weights[M_ROOT] = 5 + ne / 50; if (hasClock) weights[M_ROOTC] = 5 + ne / 50; } else weights[M_ORIGIN] = 5;
    if (opt.fixFbd) { weights[M_ROOT] = weights[M_ROOTC] = weights[M_ORIGIN] = 0; }
    if (hasClock) { weights[M_RATE] = K; weights[M_RATESCALE_JOINT] = 3; weights[M_RATESCALE_ALL] = 2; weights[M_MEAN] = 5; if (clk > 0) weights[M_SIGMA] = 5; }
    if (!opt.fixFbd) { weights[M_LAMBDA] = 3 * nFree(0); weights[M_MU] = 3 * nFree(1); weights[M_PSI] = 3 * nFree(2); weights[M_UPDOWN] = 2 * nUD(); } // per free rate, as for one interval
    if (!opt.fixFbd && nEst > 0) weights[M_SHIFT] = 5.0 * nEst;   // estimated shift times
    if (!opt.fixFbd && nEst > 0 && vary[2]) weights[M_SHIFTD] = 5.0 * nEst;  // data-guided time (and psi) proposal (its guide is the psi part)
    if (!opt.fixFbd && diffOn) { int nd = diffW[0] + diffW[1]; weights[M_DIFFH] = 4.0 * nd * ((diffFixSig ? 0 : 1) + (diffDriftSd > 0 ? 1 : 0)); weights[M_DIFFV] = 3.0 * nd; }
    weights[M_UNIT] = 2.0 * unitCons.size();   // a clade of fossils only, moved as a whole (as regraft_global moves one fossil)
    if (tipOn) {   // tip dating: only fossils that are not placed are regrafted; moves of the morphological clock
        double nfr = (double)freeF.size(); weights[M_REGRAFT_L] = nfr; weights[M_REGRAFT_G] = 2.0 * nfr;
        weights[M_MMEAN] = 5; if (mclk) { weights[M_MRATE] = mFree ? (double)mk.post.size() : KM; weights[M_MSIGMA] = 5; weights[M_MJOINT] = 3; }
        if (mk.on) weights[M_MALPHA] = 3;
        if (mT) weights[M_MTIME] = 10;
        if (mFree) weights[M_FCLADE] = nfr;   // groups of free fossils moved as one (regraft_fossil_clade)
        if (mFree && mclk) weights[M_MAUX] = 5;
        if (mclk) weights[M_MSIGNC] = 5;
    }
    if (pc) { weights[M_PRATE] = nNodes; weights[M_PMEAN] = 5; weights[M_PJOINT] = 3; }
    if (opt.tsTree && !opt.fixFbd) weights[M_TSCALE] = 5;                       // off by default (--timescale-move); --fix-fbd fixes the root
    if (opt.tsClade && extNode.size() > 1) weights[M_CSCALE] = 5;
    for (int i = 0; i < N_MOVES; i++) if (opt.noMoves.find(MOVE_NAMES[i]) != string::npos) weights[i] = 0.0;
    // relocation permutes the rates of the intervals, so it needs every rate free (and all times estimated on one window)
    if (!opt.fixFbd && estMode == 2 && nShift >= 2 && weights[M_LAMBDA] > 0 && weights[M_MU] > 0 && weights[M_PSI] > 0 && opt.noMoves.find(MOVE_NAMES[M_RELOC]) == string::npos)
        weights[M_RELOC] = 5.0 * nEst;
    cum.resize(N_MOVES); totalW = 0; for (int i = 0; i < N_MOVES; i++) { totalW += weights[i]; cum[i] = totalW; }
}

void Chain::validate() {
    // structural + density consistency check (slow): tree topology valid, labels/regions/constraint nodes correct, caches correct
    // ages and SA flags
    int nsa = 0;
    if (par[root] != -1) die("root has a parent");
    for (int v = 0; v < nNodes; v++) {
        if (v != root) { int p = par[v]; if (p < N || (c0[p] != v && c1[p] != v)) die("broken parent link"); if (age[v] > age[p] + 1e-12) { char b[200]; snprintf(b, 200, "age order violated at %d: %.10g > %.10g", v, age[v], age[p]); die(b); } }
        if (v >= N) { if (c0[v] == c1[v]) die("twin children"); if (par[c0[v]] != v || par[c1[v]] != v) die("child link"); }
    }
    for (int f = n; f < N; f++) {
        if (age[f] < winMin[f] - 1e-12 || age[f] > winMax[f] + 1e-12) die("fossil outside window " + names[f]);
        if (sa[f]) { nsa++; if (age[par[f]] != age[f]) die("SA age mismatch"); if (isSAParent(sib(f))) {} if (par[f] == root && !useOrigin) die("root SA"); }
        else if (age[par[f]] <= age[f]) { /* allowed only if numerically equal */ }
    }
    for (int v = N; v < nNodes; v++) if (c0[v] < N && c1[v] < N && sa[c0[v]] && sa[c1[v]]) die("double SA");
    // constraint sets
    vector<vector<int>> tips(nNodes);
    function<void(int)> rec;
    vector<int> order; order.reserve(nNodes);
    {
        vector<int> st{root}; while (!st.empty()) { int v = st.back(); st.pop_back(); order.push_back(v); if (v >= N) { st.push_back(c0[v]); st.push_back(c1[v]); } }
    }
    if ((int)order.size() != nNodes) die("tree not connected: " + to_string(order.size()));
    for (auto it = order.rbegin(); it != order.rend(); ++it) { int v = *it; if (v < N) tips[v] = {v}; else { tips[v] = tips[c0[v]]; tips[v].insert(tips[v].end(), tips[c1[v]].begin(), tips[c1[v]].end()); sort(tips[v].begin(), tips[v].end()); } }
    for (int f = n; f < N; f++) if (!inCrown(f)) die("crown/stem rule broken: " + names[f]);
    vector<vector<char>> mem(nCons + 1, vector<char>(N, 0));
    for (int k = 0; k <= nCons; k++) for (int t : consMembers[k]) mem[k][t] = 1;
    vector<int> newLabel(nNodes, -1); vector<int> newX(nCons + 1, -1);
    for (int k = 1; k <= nCons; k++) {
        vector<int> s = consMembers[k]; sort(s.begin(), s.end());
        for (int v = 0; v < nNodes; v++) if (tips[v] == s) { newX[k] = v; break; }
        if (newX[k] < 0) die("constraint violated: " + consName[k]);
        if (newX[k] != x[k]) die("cached constraint node wrong " + consName[k]);
    }
    for (int v = 0; v < nNodes; v++) {
        if (v == root && !useOrigin) { if (label[v] != -1) die("root label"); continue; }
        int L = 0; size_t bs = N + 1;
        for (int k = 1; k <= nCons; k++) if (consMembers[k].size() < bs && consMembers[k].size() > tips[v].size()) {
            bool sub = true; for (int q : tips[v]) if (!mem[k][q]) { sub = false; break; }
            if (sub) { L = k; bs = consMembers[k].size(); }
        }
        for (int k = 1; k <= nCons; k++) if (x[k] == v) L = parentCons[k];
        if (L != label[v]) { char b[200]; snprintf(b, 200, "label wrong at node %d: have %d want %d", v, label[v], L); die(b); }
        if (region[L].empty() || pos[v] < 0 || region[L][pos[v]] != v) die("region array inconsistent");
    }
    // extant topology: each extant internal node keeps exactly its clade of extant tips with extant on both sides
    vector<int> extCnt(nNodes, 0);
    for (auto it = order.rbegin(); it != order.rend(); ++it) { int v = *it; if (v < N) extCnt[v] = tipOn ? (int)dnaTip[v] : (v < n ? 1 : 0); else extCnt[v] = extCnt[c0[v]] + extCnt[c1[v]]; }
    for (int v : extNode) if (extCnt[c0[v]] == 0 || extCnt[c1[v]] == 0) die("extant node lost an extant child");
    int ne = 0; for (int v = N; v < nNodes; v++) if (extCnt[c0[v]] > 0 && extCnt[c1[v]] > 0) { ne++; if (!isExtInt[v]) die("non-extant node became extant"); }
    if (ne != (int)extNode.size()) die("extant internal node count changed");
    if (nsa == 0) {}
    // caches
    double a = lnFBDFull(P), r = useOrigin ? originPrior.ln(origin) : rootPrior.ln(age[root]);
    if (fabs(a - lnFBD) > 1e-6) { char b[300]; snprintf(b, 300, "lnFBD cache %.12g vs full %.12g", lnFBD, a); die(b); }
    if (fabs(r - lnRoot) > 1e-6) die("lnRoot cache");
    if (fabs(lnHyper - lnHyperFull()) > 1e-6) die("lnHyper cache");
    if (nShift > 0) { // the cached FBD quantities must match the current shift times and rates
        if (P.T != shiftT) die("cached shift times differ from the current ones");
        for (int k = 1; k < nShift; k++) if (!(shiftT[k] > shiftT[k - 1])) die("shift times not increasing");
        for (int k = 0; k < nShift; k++) if (shiftT[k] < shLo[k] || shiftT[k] > shHi[k]) die("shift time outside its window");
        SkyFBD Q = P; Q.set(lamV, muV, psiV, rho); double q = lnFBDFull(Q);
        if (fabs(q - lnFBD) > 1e-6) { char b[300]; snprintf(b, 300, "lnFBD of current rates and times %.12g vs cache %.12g", q, lnFBD); die(b); }
    }
    if (P.T != shiftT || Pn.T != shiftT) die("shift time cache");
    for (int k = 0; k < nShift; k++) if (shiftT[k] < shLo[k] || shiftT[k] > shHi[k] || (k && !(shiftT[k] > shiftT[k - 1]))) die("shift time outside its window or out of order");
    if (hasClock && fabs(rateLnPrior() - lnRatePrior) > 1e-6) die("rate prior cache");
    double d = 0; for (int j = 0; j < J; j++) { double t = useData ? termLL(j) : 0.0; d += t; if (fabs(t - tll[j]) > 1e-6) die("term cache"); } if (fabs(d - lnData) > 1e-6) die("data cache");
    if (pc && (fabs(pcLL() - lnPc) > 1e-6 || fabs(pcPrior(m) - lnPcP) > 1e-6)) die("dna pieces cache");
    if (tipOn) {   // morphology block: every branch runs from an ancestor down to a descendant; placed fossils never left their place
        if (mFree) { vector<int> was = mbpar; vector<int> wasPost = mk.post; rebuildMorphTree(true); if (mbpar != was) die("morphology tree cache (morph_free)"); }
        for (int b = 0; b < KM; b++) if (mbpar[b] >= 0 && mbch[b] >= 0 && !belowNode(mbch[b], mbpar[b])) die("morphology branch no longer a path");
        for (int b = 0; b < K; b++) if (bch[b] >= 0 && !belowNode(bch[b], bpar[b])) die("DNA branch no longer a path");
        if (mk.on) { double x = useData ? mkLL(mRates, mM, mA, true) : 0.0; mk.clearPending(); if (fabs(x - lnMorph) > 1e-6 * max(1.0, fabs(x))) die("morphology data cache (exact likelihood)"); }
        else if (fabs(morphLLGiven(mRates, mM) - lnMorph) > 1e-6) die("morphology data cache");
        if (fabs(morphPriorGiven(mRates, mM, mS) - lnMorphP) > 1e-6) die("morphological clock prior cache");
    }
}

// ---- output -----------------------------------------------------------------------------------
string Chain::newick() const {
    string s; s.reserve(nNodes * 28);
    char buf[64];
    function<void(int)> rec = [&](int v) {
        if (v < N) { s += names[v]; } else { s += '('; rec(c0[v]); s += ','; rec(c1[v]); s += ')'; }
        double bl = (v == root) ? 0.0 : age[par[v]] - age[v];
        if (v != root) { if (v < N && sa[v]) s += ":0.0"; else { snprintf(buf, 64, ":%.12g", bl); s += buf; } }
    };
    rec(root); s += ';';
    return s;
}

void Chain::writeHeader(FILE *lf, FILE *tf) {
    if (nShift == 0) fprintf(lf, "Iteration\tPosterior\tLikelihood\tPrior\tcond_age\troot_age_tree\tnum_samp_anc\tspeciation_rate\textinction_rate\tpsi\tdiversification\tturnover");
    else { // skyline: name[i], i = 1 the youngest interval [0, T1); a rate shared by all intervals is one column without index
        fprintf(lf, "Iteration\tPosterior\tLikelihood\tPrior\tcond_age\troot_age_tree\tnum_samp_anc");
        const char *rn[] = {"speciation_rate", "extinction_rate", "psi"};
        for (int w = 0; w < 3; w++) { if (nFree(w) == 1) fprintf(lf, "\t%s", rn[w]); else for (int i = 0; i < nInt; i++) fprintf(lf, "\t%s[%d]", rn[w], i + 1); }
        for (int i = 0; i < nInt; i++) fprintf(lf, "\tdiversification[%d]", i + 1);
        for (int i = 0; i < nInt; i++) fprintf(lf, "\tturnover[%d]", i + 1);
        if (nEst > 0) for (int k = 0; k < nShift; k++) fprintf(lf, "\tshift_time[%d]", k + 1);
        if (diffOn) { const char *dn[] = {"speciation", "extinction"}; for (int w = 0; w < 2; w++) if (diffW[w]) { fprintf(lf, "\tdiffusion_%s", dn[w]); if (diffDriftSd > 0) fprintf(lf, "\tdrift_%s", dn[w]); } }
    }
    if (useOrigin) fprintf(lf, "\torigin_time");
    for (auto &nm : extName) fprintf(lf, "\tage_%s", nm.c_str());
    if (hasClock) { fprintf(lf, "\tbranch_rates_mean\tmean_rt\tmean_rate"); if (clk > 0) { const char *hn[] = {"", "ucln_sigma", "gam_k", "igr_v", "acln_s"}; fprintf(lf, "\t%s", hn[clk]); } if (opt.logRates) for (int b = 0; b < K; b++) fprintf(lf, "\tbranch_rates[%d]", b + 1); }
    if (tipOn) { fprintf(lf, "\tlnL_morph\tmorph_rate"); if (mk.on) fprintf(lf, "\tmorph_alpha"); if (mclk) fprintf(lf, "\t%s\tmorph_rates_mean", mclk == 1 ? "morph_ln_sigma" : "morph_igr_v"); if (mT) fprintf(lf, "\tmorph_time_log_ratio"); if (mT == 2) fprintf(lf, "\tmorph_time_shift"); }
    if (pc) fprintf(lf, "\tlnL_dna_pieces\tbranch_rates_mean");
    if (opt.logFossils) for (int f = n; f < N; f++) fprintf(lf, "\tage_%s\tsa_%s", names[f].c_str(), names[f].c_str());
    fprintf(lf, "\n");
    fprintf(tf, "Iteration\tPosterior\tLikelihood\tPrior\tfbd_tree\n");
}

void Chain::writeLog(FILE *lf) {
    double like = lnWin + lnData + lnMorph + lnPc, prior = lnFBD + lnRoot + lnHyper + lnRatePrior + lnMorphP + lnPcP;
    int nsa = 0; for (int f = n; f < N; f++) nsa += sa[f];
    double cond = useOrigin ? origin : age[root];
    double meanR = K > 0 ? accumulate(rates.begin(), rates.end(), 0.0) / K : 0.0;
    if (nShift == 0) fprintf(lf, "%ld\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%d\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g", iter, like + prior, like, prior, cond, age[root], nsa, lamV[0], muV[0], psiV[0], lamV[0] - muV[0], muV[0] / lamV[0]);
    else {
        fprintf(lf, "%ld\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%d", iter, like + prior, like, prior, cond, age[root], nsa);
        for (int w = 0; w < 3; w++) for (int i = 0; i < nFree(w); i++) fprintf(lf, "\t%.10g", rateVec(w)[i]);
        for (int i = 0; i < nInt; i++) fprintf(lf, "\t%.10g", lamV[i] - muV[i]);
        for (int i = 0; i < nInt; i++) fprintf(lf, "\t%.10g", muV[i] / lamV[i]);
        if (nEst > 0) for (int k = 0; k < nShift; k++) fprintf(lf, "\t%.10g", shiftT[k]);
        if (diffOn) for (int w = 0; w < 2; w++) if (diffW[w]) { fprintf(lf, "\t%.10g", dSig[w]); if (diffDriftSd > 0) fprintf(lf, "\t%.10g", dAlp[w]); }
    }
    if (useOrigin) fprintf(lf, "\t%.10g", origin);
    for (int v : extNode) fprintf(lf, "\t%.10g", age[v]);
    if (hasClock) { fprintf(lf, "\t%.10g\t%.10g\t%.10g", m, meanR, meanR); if (clk > 0) fprintf(lf, "\t%.10g", sigma); if (opt.logRates) for (int b = 0; b < K; b++) fprintf(lf, "\t%.10g", rates[b]); }
    if (tipOn) { fprintf(lf, "\t%.10g\t%.10g", lnMorph, mM); if (mk.on) fprintf(lf, "\t%.10g", mA); if (mclk) fprintf(lf, "\t%.10g\t%.10g", mS, meanMRate()); if (mT) fprintf(lf, "\t%.10g", mTk); if (mT == 2) fprintf(lf, "\t%.10g", mTx); }
    if (pc) fprintf(lf, "\t%.10g\t%.10g", lnPc, m);
    if (opt.logFossils) for (int f = n; f < N; f++) fprintf(lf, "\t%.10g\t%d", age[f], (int)sa[f]);
    fprintf(lf, "\n");
}

void Chain::writeTree(FILE *tf) {
    double like = lnWin + lnData + lnMorph + lnPc, prior = lnFBD + lnRoot + lnHyper + lnRatePrior + lnMorphP + lnPcP;
    string nw = newick();
    fprintf(tf, "%ld\t%.10g\t%.10g\t%.10g\t%s\n", iter, like + prior, like, prior, nw.c_str());
}

void Chain::dumpState(FILE *f) {
    double cond = useOrigin ? origin : age[root];
    fprintf(f, "%ld", iter); // skyline: lambda, mu, psi fields are comma-separated lists, one value per interval (youngest first)
    for (int w = 0; w < 3; w++) for (int i = 0; i < nInt; i++) fprintf(f, i ? ",%.17g" : "\t%.17g", rateVec(w)[i]);
    fprintf(f, "\t%.17g\t%.17g\t", cond, m);
    for (int b = 0; b < K; b++) fprintf(f, b ? ",%.17g" : "%.17g", rates[b]);
    double fb = lnFBDFull(P), r = useOrigin ? originPrior.ln(origin) : rootPrior.ln(age[root]);
    double d = 0; for (int j = 0; j < J; j++) d += termLL(j); // data terms reported even under --no-data, for the density check
    double rp = hasClock ? rateLnPrior() : 0.0;
    int nsa = 0; for (int q = n; q < N; q++) nsa += sa[q];
    fprintf(f, "\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%d\t", fb, r, lnHyperFull(), rp, d, lnWin, nsa);
    // full precision newick
    string s; char buf[64];
    function<void(int)> rec = [&](int v) {
        if (v < N) s += names[v]; else { s += '('; rec(c0[v]); s += ','; rec(c1[v]); s += ')'; }
        if (v != root) { double bl = age[par[v]] - age[v]; if (v < N && sa[v]) s += ":0.0"; else { snprintf(buf, 64, ":%.17g", bl); s += buf; } }
    };
    rec(root); s += ';';
    fprintf(f, "%s\t%.17g", s.c_str(), sigma);
    if (nEst > 0) for (int k = 0; k < nShift; k++) fprintf(f, k ? ",%.17g" : "\t%.17g", shiftT[k]);   // estimated shift times: all K times, comma-separated
    fprintf(f, "\n");
}

void Chain::saveCheckpoint(const string &path) const {
    string tmp = path + ".tmp";
    {
        ofstream o(tmp); o << setprecision(17);
        o << iter << ' ' << burnDone << '\n' << lamV[0] << ' ' << muV[0] << ' ' << psiV[0] << ' ' << m << ' ' << sigma << ' ' << origin << ' ' << root << '\n';
        o << rng.e << '\n';
        for (int v = 0; v < nNodes; v++) o << par[v] << ' ' << c0[v] << ' ' << c1[v] << ' ' << age[v] << ' ' << int(sa[v]) << ' ' << label[v] << '\n';
        for (int k = 0; k <= nCons; k++) o << x[k] << ' ';
        o << '\n';
        for (int k = 0; k <= nCons; k++) { o << region[k].size(); for (int v : region[k]) o << ' ' << v; o << '\n'; }
        for (double r : rates) o << r << ' '; o << '\n';
        const Tune *ts[] = {&tLam, &tMu, &tPsi, &tUD, &tRootS, &tRootCo, &tOrigin, &tRate, &tMean, &tJoint, &tVec, &tSigma};
        for (auto *t : ts) o << t->val << ' ' << t->att << ' ' << t->acc << ' ' << t->totalAtt << ' ' << t->totalAcc << ' ' << t->cycles << '\n';
        for (int i = 0; i < N_MOVES_CKP; i++) o << att[i] << ' ' << acc[i] << ' '; o << '\n';
        if (nShift > 0) {
            o << "SKY " << nInt; for (int w = 0; w < 3; w++) for (int i = 0; i < nInt; i++) o << ' ' << rateVec(w)[i]; o << '\n';
            for (int i = 1; i < nInt; i++) for (int w = 0; w < 4; w++) { const Tune &t = tuneFor(w, i); o << t.val << ' ' << t.att << ' ' << t.acc << ' ' << t.totalAtt << ' ' << t.totalAcc << ' ' << t.cycles << '\n'; }
            o << lastInt << '\n';
            if (nEst > 0) {
                o << "SKYT"; for (double t : shiftT) o << ' ' << t; o << ' ' << att[M_SHIFT] << ' ' << acc[M_SHIFT] << ' ' << lastShift << '\n';
                for (const Tune &t : tSh) o << t.val << ' ' << t.att << ' ' << t.acc << ' ' << t.totalAtt << ' ' << t.totalAcc << ' ' << t.cycles << '\n';
                o << "SKYM " << att[M_SHIFTD] << ' ' << acc[M_SHIFTD] << ' ' << att[M_RELOC] << ' ' << acc[M_RELOC] << '\n';
            }
        }
        if (!unitCons.empty()) o << "UNIT " << att[M_UNIT] << ' ' << acc[M_UNIT] << '\n';
        if (diffOn) { o << "DIFF " << dSig[0] << ' ' << dSig[1] << ' ' << dAlp[0] << ' ' << dAlp[1] << ' ' << att[M_DIFFH] << ' ' << acc[M_DIFFH] << ' ' << att[M_DIFFV] << ' ' << acc[M_DIFFV] << ' ' << lastDiff << '\n';
            for (const Tune &t : tDiff) o << t.val << ' ' << t.att << ' ' << t.acc << ' ' << t.totalAtt << ' ' << t.totalAcc << ' ' << t.cycles << '\n'; }
        if (opt.tsTree || opt.tsClade) { o << "TSCALE " << att[M_TSCALE] << ' ' << acc[M_TSCALE] << ' ' << att[M_CSCALE] << ' ' << acc[M_CSCALE] << '\n';
            for (const Tune *t : {&tTS, &tCS}) o << t->val << ' ' << t->att << ' ' << t->acc << ' ' << t->totalAtt << ' ' << t->totalAcc << ' ' << t->cycles << '\n'; }
        if (tipOn) { o << "TIP " << mM << ' ' << mS; for (double r : mRates) o << ' ' << r; for (int i = M_MRATE; i <= M_MJOINT; i++) o << ' ' << att[i] << ' ' << acc[i]; o << '\n';
            for (const Tune *t : {&tMRate, &tMMean, &tMSigma, &tMJoint}) o << t->val << ' ' << t->att << ' ' << t->acc << ' ' << t->totalAtt << ' ' << t->totalAcc << ' ' << t->cycles << '\n'; }
        if (tipOn && mFree) o << "FCL " << att[M_FCLADE] << ' ' << acc[M_FCLADE] << '\n';
        if (tipOn && mclk) { o << "MAX " << att[M_MAUX] << ' ' << acc[M_MAUX] << ' ' << att[M_MSIGNC] << ' ' << acc[M_MSIGNC]; const Tune *t = &tMSigR; o << ' ' << t->val << ' ' << t->att << ' ' << t->acc << ' ' << t->totalAtt << ' ' << t->totalAcc << ' ' << t->cycles << '\n'; }
        if (mT) { o << "MTM " << mT << ' ' << mTk << ' ' << mTx << ' ' << att[M_MTIME] << ' ' << acc[M_MTIME]; for (const Tune &t : tMT) o << ' ' << t.val << ' ' << t.att << ' ' << t.acc << ' ' << t.totalAtt << ' ' << t.totalAcc << ' ' << t.cycles; o << '\n'; }
        if (tipOn && mk.on) o << "MKA " << mA << ' ' << att[M_MALPHA] << ' ' << acc[M_MALPHA] << ' ' << tMAlpha.val << ' ' << tMAlpha.att << ' ' << tMAlpha.acc << ' ' << tMAlpha.totalAtt << ' ' << tMAlpha.totalAcc << ' ' << tMAlpha.cycles << '\n';
        if (tipOn && mFree) { o << "MPO " << mk.post.size(); for (int b : mk.post) o << ' ' << b; o << '\n'; }   // order of the morphology branches: the rate moves draw from this list
        if (pc) { o << "PCR " << m; for (double r : pr) o << ' ' << r; for (int i = M_PRATE; i <= M_PJOINT; i++) o << ' ' << att[i] << ' ' << acc[i]; for (const Tune *t : {&tPR, &tPM, &tPJ}) o << ' ' << t->val << ' ' << t->att << ' ' << t->acc << ' ' << t->totalAtt << ' ' << t->totalAcc << ' ' << t->cycles; o << '\n'; }
        if (weights[M_PAIR] > 0) o << "PAIR " << att[M_PAIR] << ' ' << acc[M_PAIR] << ' ' << tPair.val << ' ' << tPair.att << ' ' << tPair.acc << ' ' << tPair.totalAtt << ' ' << tPair.totalAcc << ' ' << tPair.cycles << '\n';
        o << "END\n";
    }
    rename(tmp.c_str(), path.c_str());
}

void Chain::loadCheckpoint(const string &path) {
    ifstream in(path); if (!in) die("cannot read checkpoint " + path);
    in >> iter >> burnDone >> lamV[0] >> muV[0] >> psiV[0] >> m >> sigma >> origin >> root >> rng.e;
    uclnMu = log(m) - 0.5 * sigma * sigma;
    for (int v = 0; v < nNodes; v++) { int s, l; in >> par[v] >> c0[v] >> c1[v] >> age[v] >> s >> l; sa[v] = (char)s; label[v] = -2 - l; }
    for (int v = 0; v < nNodes; v++) { label[v] = -2 - label[v]; pos[v] = -1; }
    for (int k = 0; k <= nCons; k++) in >> x[k];
    for (auto &r : region) r.clear();
    for (int k = 0; k <= nCons; k++) { size_t cnt; in >> cnt; region[k].resize(cnt); for (size_t i = 0; i < cnt; i++) { in >> region[k][i]; pos[region[k][i]] = (int)i; } }
    for (double &r : rates) in >> r;
    Tune *ts[] = {&tLam, &tMu, &tPsi, &tUD, &tRootS, &tRootCo, &tOrigin, &tRate, &tMean, &tJoint, &tVec, &tSigma};
    for (auto *t : ts) in >> t->val >> t->att >> t->acc >> t->totalAtt >> t->totalAcc >> t->cycles;
    for (int i = 0; i < N_MOVES_CKP; i++) in >> att[i] >> acc[i];
    string e; in >> e;
    if (nShift > 0) {
        int ni = 0; if (e != "SKY") die("checkpoint has no rate-shift block (written without shifts?)"); in >> ni; if (ni != nInt) die("checkpoint has a different number of rate intervals");
        for (int w = 0; w < 3; w++) for (int i = 0; i < nInt; i++) in >> rateVec(w)[i];
        for (int i = 1; i < nInt; i++) for (int w = 0; w < 4; w++) { Tune &t = tuneFor(w, i); in >> t.val >> t.att >> t.acc >> t.totalAtt >> t.totalAcc >> t.cycles; }
        in >> lastInt >> e;
        if (e == "SKYT") {
            if (nEst == 0) die("checkpoint has estimated shift times; give the same --rate-shifts");
            for (double &t : shiftT) in >> t; in >> att[M_SHIFT] >> acc[M_SHIFT] >> lastShift;
            for (Tune &t : tSh) in >> t.val >> t.att >> t.acc >> t.totalAtt >> t.totalAcc >> t.cycles;
            P.T = Pn.T = shiftT; in >> e;
            if (e == "SKYM") { in >> att[M_SHIFTD] >> acc[M_SHIFTD] >> att[M_RELOC] >> acc[M_RELOC] >> e; }
        } else if (nEst > 0) die("checkpoint has no estimated shift times");
    } else if (e == "SKY") die("checkpoint was written with rate shifts; give the same rate_shifts");
    if (e == "UNIT") in >> att[M_UNIT] >> acc[M_UNIT] >> e;
    if (e == "DIFF") { if (!diffOn) die("checkpoint was written with --rate-diffusion; give the same option");
        in >> dSig[0] >> dSig[1] >> dAlp[0] >> dAlp[1] >> att[M_DIFFH] >> acc[M_DIFFH] >> att[M_DIFFV] >> acc[M_DIFFV] >> lastDiff;
        for (Tune &t : tDiff) in >> t.val >> t.att >> t.acc >> t.totalAtt >> t.totalAcc >> t.cycles; in >> e;
    } else if (diffOn) die("checkpoint has no rate diffusion (written without --rate-diffusion?)");
    if (e == "TSCALE") { in >> att[M_TSCALE] >> acc[M_TSCALE] >> att[M_CSCALE] >> acc[M_CSCALE];
        for (Tune *t : {&tTS, &tCS}) in >> t->val >> t->att >> t->acc >> t->totalAtt >> t->totalAcc >> t->cycles; in >> e; }
    if (e == "TIP") { if (!tipOn) die("checkpoint was written in tip-dating mode");
        in >> mM >> mS; for (double &r : mRates) in >> r; for (int i = M_MRATE; i <= M_MJOINT; i++) in >> att[i] >> acc[i];
        for (Tune *t : {&tMRate, &tMMean, &tMSigma, &tMJoint}) in >> t->val >> t->att >> t->acc >> t->totalAtt >> t->totalAcc >> t->cycles; in >> e;
    } else if (tipOn) die("checkpoint has no tip-dating block");
    if (e == "FCL") { in >> att[M_FCLADE] >> acc[M_FCLADE] >> e; }
    if (e == "MAX") { in >> att[M_MAUX] >> acc[M_MAUX] >> att[M_MSIGNC] >> acc[M_MSIGNC]; Tune *t = &tMSigR; in >> t->val >> t->att >> t->acc >> t->totalAtt >> t->totalAcc >> t->cycles >> e; }
    if (e == "MTM") { int k; in >> k; if (k != mT) die("checkpoint was written with another --morph-time"); in >> mTk >> mTx >> att[M_MTIME] >> acc[M_MTIME]; for (Tune &t : tMT) in >> t.val >> t.att >> t.acc >> t.totalAtt >> t.totalAcc >> t.cycles; in >> e; }
    else if (mT) die("checkpoint was written without --morph-time");
    if (e == "MKA") { if (!mk.on) die("checkpoint was written with the exact morphology likelihood"); in >> mA >> att[M_MALPHA] >> acc[M_MALPHA] >> tMAlpha.val >> tMAlpha.att >> tMAlpha.acc >> tMAlpha.totalAtt >> tMAlpha.totalAcc >> tMAlpha.cycles; in >> e; }
    else if (mk.on) die("checkpoint has no exact-morphology block");
    vector<int> post; if (e == "MPO") { size_t k; in >> k; if (k > (size_t)nNodes) die("truncated checkpoint"); post.resize(k); for (int &b : post) in >> b; in >> e; }
    if (e == "PCR") { if (!pc) die("checkpoint was written with --dna-pieces"); in >> m; for (double &r : pr) in >> r; for (int i = M_PRATE; i <= M_PJOINT; i++) in >> att[i] >> acc[i];
        for (Tune *t : {&tPR, &tPM, &tPJ}) in >> t->val >> t->att >> t->acc >> t->totalAtt >> t->totalAcc >> t->cycles; in >> e; } else if (pc) die("checkpoint has no --dna-pieces block");
    if (e == "PAIR") { in >> att[M_PAIR] >> acc[M_PAIR] >> tPair.val >> tPair.att >> tPair.acc >> tPair.totalAtt >> tPair.totalAcc >> tPair.cycles >> e; }   // absent in older checkpoints
    if (e != "END") die("truncated checkpoint");
    recomputeAll();
    if (!post.empty()) { vector<int> a = post, b = mk.post; sort(a.begin(), a.end()); sort(b.begin(), b.end()); if (a != b) die("checkpoint: the morphology branches do not match the tree"); mk.post = post; }
}

void Chain::summary() const {
    printf("MOVE SUMMARY (proposals / accepted / rate / tuning):\n");
    const Tune *tmap[N_MOVES] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &tRootS, &tRootCo, &tOrigin, &tRate, &tJoint, &tVec, &tMean, &tSigma, &tLam, &tMu, &tPsi, &tUD};
    for (int i = 0; i < N_MOVES; i++) {
        if (weights[i] <= 0) continue;
        printf("  %-24s %12ld %12ld %8.4f", MOVE_NAMES[i], att[i], acc[i], att[i] ? (double)acc[i] / att[i] : 0.0);
        if (tmap[i]) printf("  tune=%.4g", tmap[i]->val);
        if (i == M_SHIFT) { printf("  tune"); for (int k : estIdx) printf(" %.4g", tSh[k].val); }
        if (i == M_DIFFH) { printf("  tune (sigma lambda, mu; alpha lambda, mu) rates fixed %.4g %.4g %.4g %.4g; steps fixed %.4g %.4g %.4g %.4g", tDiff[0].val, tDiff[1].val, tDiff[2].val, tDiff[3].val, tDiff[6].val, tDiff[7].val, tDiff[8].val, tDiff[9].val); }
        if (i == M_DIFFV) { printf("  tune (lambda, mu) %.4g %.4g", tDiff[4].val, tDiff[5].val); }
        if (i == M_TSCALE) printf("  tune=%.4g", tTS.val);
        if (i == M_CSCALE) printf("  tune=%.4g", tCS.val);
        if (i == M_MALPHA) printf("  tune=%.4g", tMAlpha.val);
        if (i == M_PAIR) printf("  tune=%.4g", tPair.val);
        if (i == M_MTIME) { printf("  tune"); for (int q = 0; q < (mT == 2 ? 4 : 2); q++) printf(" %.4g", tMT[q].val); }
        if (i >= M_MRATE && i <= M_MJOINT) printf("  tune=%.4g", (i == M_MRATE ? tMRate : i == M_MMEAN ? tMMean : i == M_MSIGMA ? tMSigma : tMJoint).val);
        if (nShift > 0 && i >= M_LAMBDA && i <= M_UPDOWN) { int nf = i == M_UPDOWN ? nUD() : nFree(i - M_LAMBDA); if (nf > 1) { printf(" (interval 1)"); for (int q = 1; q < nf; q++) printf(" %.4g", tuneFor(i - M_LAMBDA, q).val); } }
        printf("\n");
    }
}

static string nowStr() { auto t = chrono::system_clock::to_time_t(chrono::system_clock::now()); string s = ctime(&t); s.pop_back(); return s; }

void Chain::run() {
    string logp = opt.prefix + ".log", tp = opt.prefix + ".trees", ckp = opt.prefix + ".ckp";
    FILE *lf, *tf, *df = nullptr;
    bool res = opt.resume;
    if (res) {
        loadCheckpoint(ckp);
        // truncate log and trees to entries <= iter
        for (const string &p : {logp, tp}) {
            ifstream in(p); string line; vector<string> keep; bool hdr = true;
            while (getline(in, line)) { if (hdr) { keep.push_back(line); hdr = false; continue; } if (line.empty()) continue; long it = atol(line.c_str()); if (it <= iter) keep.push_back(line); }
            in.close(); ofstream o(p); for (auto &l : keep) o << l << "\n";
        }
        lf = fopen(logp.c_str(), "a"); tf = fopen(tp.c_str(), "a");
        printf("RESUME from iteration %ld (%s)\n", iter, nowStr().c_str());
    } else {
        lf = fopen(logp.c_str(), "w"); tf = fopen(tp.c_str(), "w");
        writeHeader(lf, tf);
    }
    if (!opt.dumpFile.empty()) { df = fopen(opt.dumpFile.c_str(), res ? "a" : "w"); }
    if (!lf || !tf) die("cannot open output");
    printf("ffbd: taxa %d (extant %d, fossils %d), mode %s, cond %s, data %d, rho %g, moves total weight %g\n", N, n, mF, mode.c_str(), cond.c_str(), (int)useData, rho, totalW);
    if (nShift > 0) { printf("rate shifts at"); for (double t : shiftT) printf(" %g", t); printf(" Ma: %d intervals; varying across intervals:%s%s%s\n", nInt, vary[0] ? " lambda" : "", vary[1] ? " mu" : "", vary[2] ? " psi" : "");
        if (diffOn) printf("rate diffusion through time:%s%s; sigma %s%g%s, alpha %s%s\n", diffW[0] ? " lambda" : "", diffW[1] ? " mu" : "", diffFixSig ? "fixed at " : "~ Exp(", diffFixSig ? dSig[0] : diffSigRate, diffFixSig ? "" : ")", diffDriftSd > 0 ? "~ Normal(0, " : "fixed at 0", diffDriftSd > 0 ? (to_string(diffDriftSd) + ")").c_str() : "");
        if (nEst > 0) { printf("estimated shift times (start values above):"); for (int k : estIdx) printf(" T%d in [%g, %g]", k + 1, shLo[k], shHi[k]); printf("%s; ln prior density %.6g\n", estMode == 2 ? ", ordered" : "", lnShiftPrior); } }
    if (pc) printf("START lnL_dna_pieces %.8f prior %.8f\n", lnPc, lnPcP);
    printf("START lnFBD %.8f lnRoot %.8f lnHyper %.8f lnRatePrior %.8f lnData %.8f lnWin %.8f total %.8f\n", lnFBD, lnRoot, lnHyper, lnRatePrior, lnData, lnWin, lnFBD + lnRoot + lnHyper + lnRatePrior + lnData + lnWin);
    if (tipOn) { const char *mcn[] = {"strict", "ln", "igr"}; printf("tip dating: %d placed fossils, %d fossils placed by constraints, DNA block %d branches / %d terms, morphology block %d branches / %d terms (%d characters), morphological clock %s; lnMorph %.8f lnMorphPrior %.8f\n",
        (int)(mF - freeF.size()), (int)freeF.size(), K, J, mFree ? (int)mk.post.size() : KM, JM, LM, mcn[mclk], lnMorph, lnMorphP);
        if (mFree) { int nf = 0; for (int f = n; f < N; f++) nf += mTip[f]; printf("morph_free: %d taxa with characters (%d fossils); fossils with characters move within their constraints\n", nMTip, nf); } }
    if (opt.check) validate();
    auto t0 = chrono::steady_clock::now();
    long totalTarget = opt.gens;
    // burn-in with tuning (only on a fresh chain)
    if (!res && opt.burnin > 0) {
        tuning = true;
        for (long b = 0; b < opt.burnin; b++) {
            double r = rng.u() * totalW; int mv = int(lower_bound(cum.begin(), cum.end(), r) - cum.begin()); if (mv >= N_MOVES) mv = N_MOVES - 1;
            bool ok = step(mv);
            att[mv]++; if (ok) acc[mv]++;
            tuneHit(mv, ok);
            if (opt.checkPerStep) validate();
        }
        tuning = false;
        fill(att.begin(), att.end(), 0L); fill(acc.begin(), acc.end(), 0L);
        burnDone = opt.burnin;
        recomputeAll();
        printf("BURNIN done (%ld proposals), lnPost %.6f\n", opt.burnin, lnFBD + lnRoot + lnHyper + lnRatePrior + lnData + lnWin + lnMorph + lnMorphP + lnPc + lnPcP);
    }
    if (!res) { writeLog(lf); writeTree(tf); }
    long start = iter;
    for (long it = start + 1; it <= totalTarget; it++) {
        iter = it;
        double r = rng.u() * totalW; int mv = int(lower_bound(cum.begin(), cum.end(), r) - cum.begin()); if (mv >= N_MOVES) mv = N_MOVES - 1;
        bool ok = step(mv);
        att[mv]++; if (ok) acc[mv]++;
        if (opt.checkPerStep || (opt.check && it % 1000 == 0)) validate();
        if (opt.printEvery > 0 && it % opt.printEvery == 0) writeLog(lf);
        if (opt.treeEvery > 0 && it % opt.treeEvery == 0) { writeTree(tf); fflush(tf); fflush(lf); }
        if (df && opt.dumpEvery > 0 && it % opt.dumpEvery == 0) { dumpState(df); fflush(df); }
        if (opt.ckpEvery > 0 && it % opt.ckpEvery == 0) { fflush(lf); fflush(tf); saveCheckpoint(ckp); }
        if (it % 5000000 == 0) { // numerical refresh: bound floating-point drift of cached sums
            double before = lnFBD + lnData + lnRatePrior + lnRoot + lnHyper + lnMorph + lnMorphP + lnPc + lnPcP;
            recomputeAll();
            double after = lnFBD + lnData + lnRatePrior + lnRoot + lnHyper + lnMorph + lnMorphP + lnPc + lnPcP;
            if (fabs(after - before) > 1e-3) fprintf(stderr, "WARNING drift %.3g at %ld\n", after - before, it);
        }
    }
    auto t1 = chrono::steady_clock::now();
    double secs = chrono::duration<double>(t1 - t0).count();
    fclose(lf); fclose(tf); if (df) fclose(df);
    saveCheckpoint(ckp);
    printf("RUN done: %ld generations, s = %.3f\n", totalTarget - start, secs);
    summary();
    printf("FINAL lnPost %.6f\n", lnFBD + lnRoot + lnHyper + lnRatePrior + lnData + lnWin + lnMorph + lnMorphP + lnPc + lnPcP);
}

// ---- stepping-stone and path sampling of the marginal likelihood of the data (the phylogram terms) -------------------------------
// Powers beta_i = (i/K)^(1/alpha), i = K..0 (Xie et al. 2011), visited from 1 down to 0 in one chain. The target at each power is
// prior x L^beta (L = the phylogram terms; fossil windows, tree, root and clock priors are prior). Stepping-stone: sum over i of
// log mean_{samples at beta_{i-1}} exp((beta_i - beta_{i-1}) lnL). Path sampling: trapezoid rule on mean lnL over beta.
int Chain::pickMove() { double r = rng.u() * totalW; int mv = int(lower_bound(cum.begin(), cum.end(), r) - cum.begin()); return mv >= N_MOVES ? N_MOVES - 1 : mv; }
bool Chain::step(int mv) {
    switch (mv) {
        case M_NODE: return moveNode(); case M_COUPLED: return moveCoupled(); case M_FOSAGE: return moveFossilAge();
        case M_REGRAFT_L: return moveRegraft(true); case M_REGRAFT_G: return moveRegraft(false); case M_COLLEXP: return moveCollapseExpand();
        case M_ROOT: return moveRoot(false); case M_ROOTC: return moveRoot(true); case M_ORIGIN: return moveOrigin();
        case M_RATE: return moveRate(); case M_RATESCALE_JOINT: return moveJoint(); case M_RATESCALE_ALL: return moveVector(); case M_MEAN: return moveMean(); case M_SIGMA: return moveSigma();
        case M_LAMBDA: return moveFBDScale(0); case M_MU: return moveFBDScale(1); case M_PSI: return moveFBDScale(2); case M_UPDOWN: return moveUpDown(); case M_SHIFT: return moveShift(); case M_SHIFTD: return moveShiftData(); case M_RELOC: return moveRelocate(); case M_UNIT: return moveUnit(); case M_DIFFH: return moveDiffHyper(); case M_DIFFV: return moveDiffPath(); case M_TSCALE: return moveTimeScale(); case M_CSCALE: return moveCladeScale();
        case M_PRATE: return movePcRate(); case M_PMEAN: return movePcMean(); case M_PJOINT: return movePcJoint(); case M_MTIME: return moveMorphTime(); case M_PAIR: return movePair();
        case M_MRATE: return moveMorphRate(); case M_MMEAN: return moveMorphMean(); case M_MSIGMA: return moveMorphSigma(); case M_MJOINT: return moveMorphJoint(); case M_MALPHA: return moveMorphAlpha(); case M_FCLADE: return moveFossilClade(); case M_MAUX: return moveMorphAux(); case M_MSIGNC: return moveMorphSigmaRates();
    }
    return false;
}
void Chain::tuneHit(int mv, bool ok) {
    Tune *tm[N_MOVES] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &tRootS, &tRootCo, &tOrigin, &tRate, &tJoint, &tVec, &tMean, &tSigma, &tLam, &tMu, &tPsi, &tUD};
    if (mv >= M_LAMBDA && mv <= M_UPDOWN) tm[mv] = &tuneFor(mv - M_LAMBDA, lastInt); // the interval the move just used
    if (mv == M_DIFFH || mv == M_DIFFV) { Tune &t = tDiff[lastDiff]; bool slide = lastDiff == 2 || lastDiff == 3 || lastDiff == 8 || lastDiff == 9; t.hit(ok); t.adapt(slide ? 0.44 : 0.30, 1e-6, slide ? 5.0 : 3.0); return; }
    if (mv == M_TSCALE || mv == M_CSCALE) { Tune &t = mv == M_TSCALE ? tTS : tCS; t.hit(ok); t.adapt(0.30, 1e-6, 2.0); return; }
    if (mv >= M_PRATE && mv <= M_PJOINT) { Tune &t = mv == M_PRATE ? tPR : mv == M_PMEAN ? tPM : tPJ; t.hit(ok); t.adapt(0.30, 1e-6, 2.0); return; }
    if (mv == M_MTIME) { Tune &t = tMT[lastMT]; t.hit(ok); t.adapt(0.30, 1e-6, lastMT < 2 ? 20.0 : 2.0); return; }
    if (mv == M_MALPHA) { tMAlpha.hit(ok); tMAlpha.adapt(0.30, 1e-6, 2.0); return; }
    if (mv == M_PAIR) { tPair.hit(ok); tPair.adapt(0.30, 1e-6, 2.0); return; }
    if (mv == M_MSIGNC) { tMSigR.hit(ok); tMSigR.adapt(0.30, 1e-6, 2.0); return; }
    if (mv >= M_MRATE && mv <= M_MJOINT) { Tune &t = mv == M_MRATE ? tMRate : mv == M_MMEAN ? tMMean : mv == M_MSIGMA ? tMSigma : tMJoint; t.hit(ok); t.adapt(0.30, 1e-6, 2.0); return; }
    if (mv == M_SHIFT) { if (lastShiftSlide && nEst > 0) { Tune &t = tSh[lastShift]; t.hit(ok); t.adapt(0.30, 1e-6, max(1e-6, shHi[lastShift] - shLo[lastShift])); } return; }
    if (tm[mv]) { bool slide = (mv == M_ROOT || mv == M_ROOTC || mv == M_ORIGIN); tm[mv]->hit(ok); tm[mv]->adapt(slide ? 0.44 : 0.30, 1e-6, slide ? 200.0 : 2.0); }
}
void Chain::runSS() {
    const bool pF = opt.ssPower == "fbd";   // power on the FBD density (FBD model comparison) instead of the phylogram terms
    if (opt.ssPower != "fbd" && opt.ssPower != "data") die("--ss-power: data or fbd");
    if (!pF && (!useData || K == 0)) die("--ss needs mode fast with data");
    if (pF && P.off) die("--ss-power fbd with --no-fbd");
    const int KS = opt.ssStones; const char *cn[] = {"exp", "ln", "gam", "igr", "acln"};
    vector<double> pw(KS + 1); for (int i = 0; i <= KS; i++) pw[i] = pow((double)i / KS, 1.0 / opt.ssAlpha);
    FILE *pf = fopen((opt.prefix + ".pp").c_str(), "w"); if (!pf) die("cannot open output");
    fprintf(pf, pF ? "stone\tpower\titeration\tlnFBD\tlnData\n" : "stone\tpower\titeration\tlikelihood\tprior_clock\n");
    printf("ffbd ss: taxa %d (extant %d, fossils %d), clock %s, hyper prior rate %g, %d+1 powers (alpha %g), %ld proposals per power after %ld burn-in, sample every %ld\n",
           N, n, mF, cn[clk], hyperRate, KS, opt.ssAlpha, opt.ssGens, opt.ssBurn, opt.ssEvery);
    auto t0 = chrono::steady_clock::now();
    beta = 1.0;
    for (long b = 0; b < opt.burnin; b++) { int mv = pickMove(); bool ok = step(mv); tuneHit(mv, ok); }
    recomputeAll();
    vector<vector<double>> L(KS + 1); long it = 0;
    for (int i = KS; i >= 0; i--) {
        if (pF) betaF = pw[i]; else beta = pw[i];
        for (long b = 0; b < opt.ssBurn; b++) { int mv = pickMove(); bool ok = step(mv); tuneHit(mv, ok); }
        for (long g = 1; g <= opt.ssGens; g++) {
            int mv = pickMove(); bool ok = step(mv); att[mv]++; if (ok) acc[mv]++; it++;
            if (g % opt.ssEvery == 0) {
                if (pF) { L[i].push_back(lnFBD); fprintf(pf, "%d\t%.10g\t%ld\t%.10g\t%.10g\n", i, betaF, it, lnFBD, lnData); }
                else { L[i].push_back(lnData + lnMorph + lnPc); fprintf(pf, "%d\t%.10g\t%ld\t%.10g\t%.10g\n", i, beta, it, lnData + lnMorph + lnPc, lnRatePrior + lnMorphP + lnPcP); }
            }
            if (it % 5000000 == 0) recomputeAll();
            if (opt.checkPerStep) validate();
        }
        if (opt.check) validate();
        double mL = accumulate(L[i].begin(), L[i].end(), 0.0) / L[i].size();
        printf("power %3d  beta %.6g  mean lnL %.6f  (%.0f s)\n", i, pF ? betaF : beta, mL, chrono::duration<double>(chrono::steady_clock::now() - t0).count()); fflush(stdout);
    }
    fclose(pf);
    double ss = 0, ps = 0;
    for (int i = 1; i <= KS; i++) {
        double d = pw[i] - pw[i - 1], mx = -INFINITY, acc_ = 0;
        for (double l : L[i - 1]) mx = max(mx, d * l);
        for (double l : L[i - 1]) acc_ += exp(d * l - mx);
        ss += mx + log(acc_ / L[i - 1].size());
        double m1 = accumulate(L[i].begin(), L[i].end(), 0.0) / L[i].size(), m0 = accumulate(L[i - 1].begin(), L[i - 1].end(), 0.0) / L[i - 1].size();
        ps += d * 0.5 * (m1 + m0);
    }
    FILE *mf = fopen((opt.prefix + ".ml.tsv").c_str(), "w");
    if (pF) fprintf(mf, "clock\thyper_rate\tpowers\talpha\tgens_per_power\tseed\tstepping_stone\tpath_sampling\tpower_on\tshifts\n%s\t%g\t%d\t%g\t%ld\t%llu\t%.6f\t%.6f\tfbd\t%s\n",
                    cn[clk], hyperRate, KS + 1, opt.ssAlpha, opt.ssGens, (unsigned long long)opt.seed, ss, ps, nShift == 0 ? "none" : (opt.rateShifts.empty() ? "input" : opt.rateShifts.c_str()));
    else fprintf(mf, "clock\thyper_rate\tpowers\talpha\tgens_per_power\tseed\tstepping_stone\tpath_sampling\n%s\t%g\t%d\t%g\t%ld\t%llu\t%.6f\t%.6f\n",
            cn[clk], hyperRate, KS + 1, opt.ssAlpha, opt.ssGens, (unsigned long long)opt.seed, ss, ps);
    fclose(mf);
    printf("ML stepping-stone %.6f path %.6f (%.0f s)\n", ss, ps, chrono::duration<double>(chrono::steady_clock::now() - t0).count());
    summary();
}

// ---- heated chains: Metropolis-coupled MCMC (Geyer 1991; Altekar et al. 2004) --------------------------------------------------
// K copies of the chain run side by side. Copy r (rank r = 0 cold, ..., K-1 hottest) targets the posterior with the FBD density
// (--heat-on fbd, the default) or the FBD density and the phylogram terms (--heat-on all) raised to the power h_r = H^(r/(K-1)),
// H = --hottest; the priors are not heated. Each copy has its own random-number stream. After every --swap-every proposals of each
// copy, one pair of neighbouring ranks (r, r+1) is chosen at random and their states swapped with probability
// min(1, exp((h_r - h_{r+1}) (X_{r+1} - X_r))), X = the heated log density at power 1 (b_F lnFBD [+ b_D lnData], b = stepping-stone
// powers, 1 outside the stepping-stone). The swap exchanges the heats between the copies (same as exchanging states). Only the cold
// copy is logged, so the output is a sample of the posterior. Results do not depend on --threads (one thread per copy by default).
struct Heated {
    Options o; int Kc; vector<unique_ptr<Chain>> C; vector<double> h; vector<int> objAt, rankOf; RNG srng;
    vector<long> swAtt, swAcc, coldTime; double baseF = 1.0, baseD = 1.0; bool all = false;
    int nThr = 1; vector<thread> th; mutex mtx; condition_variable cvGo, cvDone; long gen = 0; int done = 0; bool stop = false;
    long blockN = 0; bool blockTune = false;
    explicit Heated(const Options &o_) : o(o_), Kc(o_.heated), srng(o_.seed * 0x9E3779B97F4A7C15ULL + 12345) {
        if (o.heatOn != "fbd" && o.heatOn != "all") die("--heat-on: fbd or all");
        if (!(o.hottest > 0 && o.hottest < 1)) die("--hottest must be between 0 and 1");
        if (o.swapEvery <= 0) die("--swap-every must be positive");
        if (!o.dumpFile.empty()) die("--dump is not available with --heated");
        all = o.heatOn == "all";
        C.emplace_back(new Chain(o)); C[0]->read(o.input); C[0]->init();
        if (C[0]->P.off && !all) die("--heated with --no-fbd needs --heat-on all");
        for (int i = 1; i < Kc; i++) { C.emplace_back(new Chain(*C[0])); C[i]->rng = RNG(o.seed + 0x5851F42D4C957F2DULL * (uint64_t)i); }
        h.resize(Kc); for (int r = 0; r < Kc; r++) h[r] = pow(o.hottest, (double)r / (Kc - 1));
        objAt.resize(Kc); rankOf.resize(Kc); for (int i = 0; i < Kc; i++) objAt[i] = rankOf[i] = i;
        swAtt.assign(Kc - 1, 0); swAcc.assign(Kc - 1, 0); coldTime.assign(Kc, 0);
        nThr = o.threads > 0 ? min(o.threads, Kc) : Kc;
        for (int t = 1; t < nThr; t++) th.emplace_back([this, t] { worker(t); });
    }
    ~Heated() { { lock_guard<mutex> l(mtx); stop = true; gen++; } cvGo.notify_all(); for (auto &t : th) t.join(); }
    Chain &cold() { return *C[objAt[0]]; }
    void applyPowers() { for (int i = 0; i < Kc; i++) { double hh = h[rankOf[i]]; C[i]->betaF = baseF * hh; C[i]->beta = all ? baseD * hh : baseD; } }
    double X(const Chain &c) const { return baseF * c.lnFBD + (all ? baseD * (c.lnData + c.lnMorph + c.lnPc) : 0.0); }
    void runBlock(int t) {
        for (int i = t; i < Kc; i += nThr) {
            Chain &c = *C[i];
            for (long g = 0; g < blockN; g++) {
                int mv = c.pickMove(); bool ok = c.step(mv);
                if (blockTune) c.tuneHit(mv, ok); else { c.att[mv]++; if (ok) c.acc[mv]++; }
                if (c.opt.checkPerStep) c.validate();
            }
        }
    }
    void worker(int t) {
        long seen = 0;
        for (;;) {
            { unique_lock<mutex> l(mtx); cvGo.wait(l, [&] { return gen != seen; }); seen = gen; if (stop) return; }
            runBlock(t);
            { lock_guard<mutex> l(mtx); done++; } cvDone.notify_one();
        }
    }
    void advance(long n, bool tune) {   // every copy n proposals (in parallel), then one swap attempt
        blockN = n; blockTune = tune;
        if (nThr > 1) { { lock_guard<mutex> l(mtx); done = 0; gen++; } cvGo.notify_all(); }
        runBlock(0);
        if (nThr > 1) { unique_lock<mutex> l(mtx); cvDone.wait(l, [&] { return done == nThr - 1; }); }
        int r = srng.below(Kc - 1); int a = objAt[r], b = objAt[r + 1];
        double lr = (h[r] - h[r + 1]) * (X(*C[b]) - X(*C[a]));
        swAtt[r]++;
        if (log(srng.u()) < lr) { swAcc[r]++; objAt[r] = b; objAt[r + 1] = a; rankOf[a] = r + 1; rankOf[b] = r; applyPowers(); }
        coldTime[objAt[0]]++;
    }
    void need(long x, const char *what) { if (x % o.swapEvery) die(string(what) + " must be a multiple of --swap-every (" + to_string(o.swapEvery) + ")"); }
    void report() {
        printf("HEATED CHAINS: %d, powers", Kc); for (double x : h) printf(" %.4g", x); printf(" (heated: %s); swap acceptance by neighbouring ranks:", all ? "FBD and data" : "FBD");
        for (int r = 0; r + 1 < Kc; r++) printf(" %d-%d %.3f", r, r + 1, swAtt[r] ? (double)swAcc[r] / swAtt[r] : 0.0);
        long tot = 0; for (long c : coldTime) tot += c; printf("; share of time each copy was cold:"); for (long c : coldTime) printf(" %.3f", tot ? (double)c / tot : 0.0); printf("\n");
    }
    string ckp(int i) const { return o.prefix + (i ? ".c" + to_string(i) : string("")) + ".ckp"; }
    void saveAll() {
        for (int i = 0; i < Kc; i++) C[i]->saveCheckpoint(ckp(i));
        string p = o.prefix + ".mc3", tmp = p + ".tmp";
        { ofstream f(tmp); f << setprecision(17) << Kc << '\n'; for (int i = 0; i < Kc; i++) f << rankOf[i] << ' '; f << '\n';
          for (int r = 0; r + 1 < Kc; r++) f << swAtt[r] << ' ' << swAcc[r] << ' '; f << '\n'; for (long c : coldTime) f << c << ' '; f << '\n' << srng.e << '\n'; }
        rename(tmp.c_str(), p.c_str());
    }
    void loadAll() {
        for (int i = 0; i < Kc; i++) C[i]->loadCheckpoint(ckp(i));
        ifstream f(o.prefix + ".mc3"); if (!f) die("cannot read " + o.prefix + ".mc3"); int k; f >> k; if (k != Kc) die("checkpoint was written with another --heated");
        for (int i = 0; i < Kc; i++) { f >> rankOf[i]; objAt[rankOf[i]] = i; }
        for (int r = 0; r + 1 < Kc; r++) f >> swAtt[r] >> swAcc[r]; for (long &c : coldTime) f >> c; f >> srng.e;
        if (!f) die("truncated " + o.prefix + ".mc3");
    }
    void burn(long n) {
        need(n, "--burnin"); applyPowers();
        for (auto &c : C) c->tuning = true;
        for (long b = 0; b < n; b += o.swapEvery) advance(o.swapEvery, true);
        for (auto &c : C) { c->tuning = false; fill(c->att.begin(), c->att.end(), 0L); fill(c->acc.begin(), c->acc.end(), 0L); c->recomputeAll(); }
    }
    void run() {
        string logp = o.prefix + ".log", tp = o.prefix + ".trees";
        for (long x : {o.gens, o.printEvery, o.treeEvery, o.ckpEvery}) if (x > 0) need(x, "--gens, --print, --tree-print and --checkpoint");
        FILE *lf, *tf;
        if (o.resume) {
            loadAll();
            long iter = C[0]->iter;
            for (const string &p : {logp, tp}) {
                ifstream in(p); string line; vector<string> keep; bool hdr = true;
                while (getline(in, line)) { if (hdr) { keep.push_back(line); hdr = false; continue; } if (line.empty()) continue; if (atol(line.c_str()) <= iter) keep.push_back(line); }
                in.close(); ofstream of(p); for (auto &l : keep) of << l << "\n";
            }
            lf = fopen(logp.c_str(), "a"); tf = fopen(tp.c_str(), "a");
            printf("RESUME from iteration %ld (%s)\n", iter, nowStr().c_str());
        } else { lf = fopen(logp.c_str(), "w"); tf = fopen(tp.c_str(), "w"); C[0]->writeHeader(lf, tf); }
        if (!lf || !tf) die("cannot open output");
        applyPowers();
        Chain &c0 = *C[0];
        printf("ffbd: taxa %d (extant %d, fossils %d), mode %s, cond %s, data %d, rho %g, moves total weight %g\n", c0.N, c0.n, c0.mF, c0.mode.c_str(), c0.cond.c_str(), (int)c0.useData, c0.rho, c0.totalW);
        printf("heated chains: %d copies, powers", Kc); for (double x : h) printf(" %.4g", x); printf(" on the %s, swap every %ld proposals, %d threads\n", all ? "FBD density and phylogram terms" : "FBD density", o.swapEvery, nThr);
        if (o.check) for (auto &c : C) c->validate();
        auto t0 = chrono::steady_clock::now();
        if (!o.resume) { if (o.burnin > 0) { burn(o.burnin); for (auto &c : C) c->burnDone = o.burnin; Chain &cc = cold();
                printf("BURNIN done (%ld proposals per copy), cold lnPost %.6f\n", o.burnin, cc.lnFBD + cc.lnRoot + cc.lnHyper + cc.lnRatePrior + cc.lnData + cc.lnWin + cc.lnMorph + cc.lnMorphP + cc.lnPc + cc.lnPcP); }
            cold().writeLog(lf); cold().writeTree(tf); }
        for (long it = C[0]->iter; it < o.gens; ) {
            advance(o.swapEvery, false); it += o.swapEvery; for (auto &c : C) c->iter = it;
            if (o.check && it % 1000 == 0) for (auto &c : C) c->validate();
            if (o.printEvery > 0 && it % o.printEvery == 0) cold().writeLog(lf);
            if (o.treeEvery > 0 && it % o.treeEvery == 0) { cold().writeTree(tf); fflush(tf); fflush(lf); }
            if (o.ckpEvery > 0 && it % o.ckpEvery == 0) { fflush(lf); fflush(tf); saveAll(); }
            if (it % 5000000 == 0) for (auto &c : C) {
                double before = c->lnFBD + c->lnData + c->lnRatePrior + c->lnRoot + c->lnHyper + c->lnMorph + c->lnMorphP + c->lnPc + c->lnPcP; c->recomputeAll();
                double after = c->lnFBD + c->lnData + c->lnRatePrior + c->lnRoot + c->lnHyper + c->lnMorph + c->lnMorphP + c->lnPc + c->lnPcP;
                if (fabs(after - before) > 1e-3) fprintf(stderr, "WARNING drift %.3g at %ld\n", after - before, it);
            }
        }
        fclose(lf); fclose(tf); saveAll();
        printf("RUN done: %ld generations per copy, s = %.3f\n", o.gens, chrono::duration<double>(chrono::steady_clock::now() - t0).count());
        report(); cold().summary();
        Chain &cc = cold(); printf("FINAL lnPost %.6f\n", cc.lnFBD + cc.lnRoot + cc.lnHyper + cc.lnRatePrior + cc.lnData + cc.lnWin + cc.lnMorph + cc.lnMorphP + cc.lnPc + cc.lnPcP);
    }
    void runSS() {   // stepping-stone (Chain::runSS) with the cold copy sampled; the stone's power multiplies the heats
        Chain &c0 = *C[0];
        const bool pF = o.ssPower == "fbd";
        if (o.ssPower != "fbd" && o.ssPower != "data") die("--ss-power: data or fbd");
        if (!pF && (!c0.useData || c0.K == 0)) die("--ss needs mode fast with data");
        if (pF && c0.P.off) die("--ss-power fbd with --no-fbd");
        if (!pF && !all) die("--ss-power data with --heated needs --heat-on all (the stepping-stone power is on the phylogram terms)");
        need(o.ssGens, "--ss-gens"); need(o.ssEvery, "--ss-every"); need(o.ssBurn, "--ss-burn");
        const int KS = o.ssStones; const char *cn[] = {"exp", "ln", "gam", "igr", "acln"};
        vector<double> pw(KS + 1); for (int i = 0; i <= KS; i++) pw[i] = pow((double)i / KS, 1.0 / o.ssAlpha);
        FILE *pf = fopen((o.prefix + ".pp").c_str(), "w"); if (!pf) die("cannot open output");
        fprintf(pf, pF ? "stone\tpower\titeration\tlnFBD\tlnData\n" : "stone\tpower\titeration\tlikelihood\tprior_clock\n");
        printf("ffbd ss: taxa %d (extant %d, fossils %d), clock %s, hyper prior rate %g, %d+1 powers (alpha %g), %ld proposals per power after %ld burn-in, sample every %ld\n",
               c0.N, c0.n, c0.mF, cn[c0.clk], c0.hyperRate, KS, o.ssAlpha, o.ssGens, o.ssBurn, o.ssEvery);
        printf("heated chains: %d copies, powers", Kc); for (double x : h) printf(" %.4g", x); printf(" (times the stone's power) on the %s, swap every %ld, %d threads\n", all ? "FBD density and phylogram terms" : "FBD density", o.swapEvery, nThr);
        auto t0 = chrono::steady_clock::now();
        baseF = 1.0; baseD = 1.0; if (o.burnin > 0) burn(o.burnin);
        vector<vector<double>> L(KS + 1); long it = 0;
        for (int i = KS; i >= 0; i--) {
            if (pF) baseF = pw[i]; else baseD = pw[i];
            applyPowers();
            for (auto &c : C) c->tuning = true;
            for (long b = 0; b < o.ssBurn; b += o.swapEvery) advance(o.swapEvery, true);
            for (auto &c : C) c->tuning = false;
            for (long g = o.swapEvery; g <= o.ssGens; g += o.swapEvery) {
                advance(o.swapEvery, false); it += o.swapEvery;
                if (g % o.ssEvery == 0) {
                    Chain &cc = cold();
                    if (pF) { L[i].push_back(cc.lnFBD); fprintf(pf, "%d\t%.10g\t%ld\t%.10g\t%.10g\n", i, baseF, it, cc.lnFBD, cc.lnData); }
                    else { L[i].push_back(cc.lnData + cc.lnMorph + cc.lnPc); fprintf(pf, "%d\t%.10g\t%ld\t%.10g\t%.10g\n", i, baseD, it, cc.lnData + cc.lnMorph + cc.lnPc, cc.lnRatePrior + cc.lnMorphP + cc.lnPcP); }
                }
                if (it % 5000000 == 0) for (auto &c : C) c->recomputeAll();
            }
            if (o.check) for (auto &c : C) c->validate();
            double mL = accumulate(L[i].begin(), L[i].end(), 0.0) / L[i].size();
            printf("power %3d  beta %.6g  mean lnL %.6f  (%.0f s)\n", i, pF ? baseF : baseD, mL, chrono::duration<double>(chrono::steady_clock::now() - t0).count()); fflush(stdout);
        }
        fclose(pf);
        double ss = 0, ps = 0;
        for (int i = 1; i <= KS; i++) {
            double d = pw[i] - pw[i - 1], mx = -INFINITY, acc_ = 0;
            for (double l : L[i - 1]) mx = max(mx, d * l);
            for (double l : L[i - 1]) acc_ += exp(d * l - mx);
            ss += mx + log(acc_ / L[i - 1].size());
            double m1 = accumulate(L[i].begin(), L[i].end(), 0.0) / L[i].size(), m0 = accumulate(L[i - 1].begin(), L[i - 1].end(), 0.0) / L[i - 1].size();
            ps += d * 0.5 * (m1 + m0);
        }
        FILE *mf = fopen((o.prefix + ".ml.tsv").c_str(), "w");
        if (pF) fprintf(mf, "clock\thyper_rate\tpowers\talpha\tgens_per_power\tseed\tstepping_stone\tpath_sampling\tpower_on\tshifts\theated\n%s\t%g\t%d\t%g\t%ld\t%llu\t%.6f\t%.6f\tfbd\t%s\t%d\n",
                        cn[c0.clk], c0.hyperRate, KS + 1, o.ssAlpha, o.ssGens, (unsigned long long)o.seed, ss, ps, c0.nShift == 0 ? "none" : (o.rateShifts.empty() ? "input" : o.rateShifts.c_str()), Kc);
        else fprintf(mf, "clock\thyper_rate\tpowers\talpha\tgens_per_power\tseed\tstepping_stone\tpath_sampling\theated\n%s\t%g\t%d\t%g\t%ld\t%llu\t%.6f\t%.6f\t%d\n",
                cn[c0.clk], c0.hyperRate, KS + 1, o.ssAlpha, o.ssGens, (unsigned long long)o.seed, ss, ps, Kc);
        fclose(mf);
        printf("ML stepping-stone %.6f path %.6f (%.0f s)\n", ss, ps, chrono::duration<double>(chrono::steady_clock::now() - t0).count());
        report(); cold().summary();
    }
};
static void runHeated(const Options &o) {
    Heated H(o);
    if (o.ssStones > 0) { if (o.ssGens <= 0 || o.ssEvery <= 0) die("--ss needs --ss-gens and --ss-every"); H.runSS(); } else H.run();
}

static void usage() {
    cerr << "usage: ffbd run INPUT --prefix P --seed S --gens G [--print N] [--tree-print N] [--checkpoint N] [--burnin N] [--mode fast|control] [--no-data] [--resume] [--check|--check-every-step] [--rb-sa-move (testing only, not reversible)] [--log-rates] [--dump FILE --dump-every N]\n"
            "       [--fix-fbd] [--no-fbd] [--no-moves MOVE1,MOVE2,...]   fixed FBD rates and root; no FBD density; moves switched off (tests)\n"
            "       [--clock exp|ln|gam|igr|acln] [--hyper-rate R] [--init-hyper X]\n"
            "       [--rate-shifts T1,T2,...|none] [--shift-rates lambda,mu,psi]   piecewise-constant FBD rates (override input keywords rate_shifts, shift_rates)\n"
            "       [--rate-shifts free:K [--shift-window lo,hi] | lo:hi,lo:hi,... | mass-extinctions]   estimated shift times, or preset ages\n"
            "       [--rate-shifts grid:K [--shift-window lo,hi]]   K fixed, equally spaced shift times\n"
            "       [--rate-diffusion lambda,mu|none] [--diffusion-prior R,S] [--diffusion-sigma X]   lambda and/or mu diffuse through time across the intervals (fixed shift times); sigma ~ Exp(R), alpha ~ Normal(0, S), S = 0: no drift (default sqrt(span),1/span, span = the oldest shift time); --diffusion-sigma fixes sigma at X\n"
            "       marginal likelihood: --ss K --ss-gens G [--ss-burn B] [--ss-every E] [--ss-alpha 0.3] [--burnin N] [--ss-power data|fbd]   writes PREFIX.pp, PREFIX.ml.tsv\n"
            "       heated chains: --heated K [--hottest 0.3] [--heat-on fbd|all] [--swap-every 1000] [--threads T]   Metropolis-coupled MCMC; the cold chain is logged\n"
            "                      tip dating with moving fossils: on by default (--heated 4 --hottest 0.5 --heat-on all); --heated 1 for a single chain\n"
            "       [--timescale-move [tree|clade|both]]   off by default; adds moves that rescale time (all node ages x c, rates / c); for trees with few, wide calibrations (default both)\n"
            "       [--pair-move]   off by default; adds a move that scales a node and its parent together (rates keep rate x time); for nodes joined by a very short branch\n"
            "       tip dating (input with tip_dating 1, from scripts/ffbd_tipdate.py; TIP_DATING.md): [--morph-clock strict|ln|igr] [--morph-rate-prior R] [--morph-hyper-rate R]   morphological clock (default strict), mean rate ~ Exp(R) (default 1)\n"
            "       [--morph-time none|trend|shift] [--morph-time-sd S]   the morphological rate changes through time: a steady trend from the root to the present, or one shift; log(rate at the root / rate today) ~ Normal(0, S) (default none; S 1.5)\n"
            "                      [--dna-terms auto|normal|poisson] [--dna-pieces|--no-dna-pieces] [--log-fossils]   DNA terms (auto: poisson in tip dating, normal otherwise); one DNA rate per piece of a living branch split by fossils, or per branch; log each fossil's age and sampled-ancestor state\n";
    exit(2);
}

// Defaults of the heated chains. Input with moving fossils that have characters (morph_free 1, from scripts/ffbd_tipdate.py): 4 copies,
// powers 1 to 0.5 on the FBD density, the phylogram and the characters, because a single chain can leave a fossil where it started
// (TIP_DATING.md). --heated 1 gives a single chain. Every other input: a single chain; with --heated K, powers 1 to 0.3 on the FBD density.
static void heatedDefaults(Options &o) {
    bool mf = false; { ifstream f(o.input); string l; while (getline(f, l)) if (l.compare(0, 11, "morph_free ") == 0) { mf = atoi(l.c_str() + 11) != 0; break; } }
    if (o.heated == 0) {
        o.heated = 1;
        bool plainCkp = o.resume && !ifstream(o.prefix + ".mc3") && ifstream(o.prefix + ".ckp");   // a run started as a single chain goes on as one
        if (mf && o.ssStones == 0 && o.dumpFile.empty() && o.evalShifts.empty() && !plainCkp) {
            o.heated = 4;
            if (o.threads <= 0) { int hw = (int)thread::hardware_concurrency(); if (hw > 0) o.threads = min(hw, 4); }
            if (o.swapEvery < 0) { long g = 1000; for (long x : {o.gens, o.printEvery, o.treeEvery, o.ckpEvery, o.burnin}) if (x > 0) g = std::gcd(g, x); if (g >= 100) o.swapEvery = g; }
            printf("tip dating, moving fossils: heated chains by default (--heated 1 for a single chain)\n");
        }
    }
    if (o.hottest < 0) o.hottest = mf ? 0.5 : 0.3;
    if (o.heatOn.empty()) o.heatOn = mf ? "all" : "fbd";
    if (o.swapEvery < 0) o.swapEvery = 1000;
}

int main(int argc, char **argv) {
    if (argc < 3) usage();
    string cmd = argv[1];
    if (cmd != "run") usage();
    Options o; o.input = argv[2];
    for (int i = 3; i < argc; i++) {
        string a = argv[i];
        auto val = [&]() { if (i + 1 >= argc) usage(); return string(argv[++i]); };
        if (a == "--prefix") o.prefix = val(); else if (a == "--seed") o.seed = stoull(val()); else if (a == "--gens") o.gens = stol(val());
        else if (a == "--print") o.printEvery = stol(val()); else if (a == "--tree-print") o.treeEvery = stol(val()); else if (a == "--checkpoint") o.ckpEvery = stol(val());
        else if (a == "--burnin") o.burnin = stol(val()); else if (a == "--mode") o.mode = val(); else if (a == "--no-data") o.noData = true;
        else if (a == "--resume") o.resume = true; else if (a == "--check") o.check = true; else if (a == "--check-every-step") { o.check = true; o.checkPerStep = true; }
        else if (a == "--rb-sa-move") o.rbSA = true; else if (a == "--log-rates") o.logRates = true; else if (a == "--dna-pieces") o.dnaPieces = 1; else if (a == "--no-dna-pieces") o.dnaPieces = 0; else if (a == "--log-fossils") o.logFossils = true; else if (a == "--fix-fbd") o.fixFbd = true;
        else if (a == "--no-moves") o.noMoves = val(); else if (a == "--dump") o.dumpFile = val(); else if (a == "--dump-every") o.dumpEvery = stol(val());
        else if (a == "--clock") o.clock = val(); else if (a == "--hyper-rate") o.hyperRate = stod(val()); else if (a == "--init-hyper") o.initHyper = stod(val());
        else if (a == "--ss") o.ssStones = stoi(val()); else if (a == "--ss-alpha") o.ssAlpha = stod(val()); else if (a == "--ss-gens") o.ssGens = stol(val());
        else if (a == "--ss-burn") o.ssBurn = stol(val()); else if (a == "--ss-every") o.ssEvery = stol(val());
        else if (a == "--no-fbd") o.noFbd = true; else if (a == "--rate-shifts") o.rateShifts = val(); else if (a == "--shift-rates") o.shiftRates = val();
        else if (a == "--rate-diffusion") o.rateDiffusion = val(); else if (a == "--diffusion-prior") o.diffusionPrior = val(); else if (a == "--diffusion-sigma") o.diffusionSigma = stod(val());
        else if (a == "--shift-window") o.shiftWindow = val(); else if (a == "--ss-power") o.ssPower = val(); else if (a == "--eval-shifts") o.evalShifts = val();
        else if (a == "--heated") { o.heated = stoi(val()); if (o.heated < 1) die("--heated must be 1 or more"); } else if (a == "--hottest") { o.hottest = stod(val()); if (!(o.hottest > 0 && o.hottest < 1)) die("--hottest must be between 0 and 1"); } else if (a == "--heat-on") o.heatOn = val();
        else if (a == "--swap-every") { o.swapEvery = stol(val()); if (o.swapEvery <= 0) die("--swap-every must be positive"); } else if (a == "--threads") o.threads = stoi(val());
        else if (a == "--dna-terms") { o.dnaTerms = val(); if (o.dnaTerms != "auto" && o.dnaTerms != "normal" && o.dnaTerms != "poisson") die("--dna-terms must be auto, normal or poisson"); } else if (a == "--morph-clock") o.morphClock = val(); else if (a == "--morph-time") o.morphTime = val(); else if (a == "--morph-time-sd") o.morphTimeSd = stod(val()); else if (a == "--morph-rate-prior") o.morphRatePrior = stod(val()); else if (a == "--morph-hyper-rate") o.morphHyperRate = stod(val());
        else if (a == "--pair-move") o.pairMove = true;
        else if (a == "--timescale-move") { string w = (i + 1 < argc && argv[i + 1][0] != '-') ? string(argv[++i]) : string("both");
            if (w == "tree") o.tsTree = true; else if (w == "clade") o.tsClade = true; else if (w == "both") o.tsTree = o.tsClade = true; else die("--timescale-move: tree, clade or both"); }
        else usage();
    }
    heatedDefaults(o);
    if (o.heated > 1 && o.evalShifts.empty()) { runHeated(o); return 0; }
    Chain c(o); c.read(o.input); c.init();
    if (!o.evalShifts.empty()) { // test option: the FBD density of the start tree and rates at each line of shift times (one per interval boundary)
        if (c.nShift == 0) die("--eval-shifts needs --rate-shifts with the same number of shifts");
        istream *is = &cin; ifstream f; if (o.evalShifts != "-") { f.open(o.evalShifts); if (!f) die("cannot open " + o.evalShifts); is = &f; }
        string line; char buf[64];
        while (getline(*is, line)) {
            istringstream ls(line); for (int k = 0; k < c.nShift; k++) if (!(ls >> c.Pn.T[k])) die("--eval-shifts: each line needs " + to_string(c.nShift) + " times");
            for (int k = 1; k < c.nShift; k++) if (!(c.Pn.T[k] > c.Pn.T[k - 1])) die("--eval-shifts: times must increase");
            c.Pn.set(c.lamV, c.muV, c.psiV, c.rho); snprintf(buf, 64, "%.12f\n", c.lnFBDFull(c.Pn)); fputs(buf, stdout);
        }
        return 0;
    }
    if (o.ssStones > 0) { if (o.ssGens <= 0 || o.ssEvery <= 0) usage(); c.runSS(); } else c.run();
    return 0;
}

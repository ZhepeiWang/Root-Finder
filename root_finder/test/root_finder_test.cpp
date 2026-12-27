#include "root_finder/root_finder.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <set>
#include <utility>
#include <vector>

namespace
{

int g_failures = 0;

Eigen::VectorXd polyMulRef(const Eigen::VectorXd &a, const Eigen::VectorXd &b)
{
    Eigen::VectorXd c = Eigen::VectorXd::Zero(a.size() + b.size() - 1);
    for (int i = 0; i < a.size(); ++i)
    {
        for (int j = 0; j < b.size(); ++j)
        {
            c(i + j) += a(i) * b(j);
        }
    }
    return c;
}

Eigen::VectorXd makePoly(const std::vector<double> &realRoots,
                         const std::vector<std::pair<double, double>> &cplxPairs = std::vector<std::pair<double, double>>(),
                         double lead = 1.0)
{
    Eigen::VectorXd p(1);
    p(0) = lead;
    for (size_t i = 0; i < realRoots.size(); ++i)
    {
        Eigen::VectorXd f(2);
        f << 1.0, -realRoots[i];
        p = polyMulRef(p, f);
    }
    for (size_t i = 0; i < cplxPairs.size(); ++i)
    {
        double re = cplxPairs[i].first;
        double im = cplxPairs[i].second;
        Eigen::VectorXd f(3);
        f << 1.0, -2.0 * re, re * re + im * im;
        p = polyMulRef(p, f);
    }
    return p;
}

void checkRoots(const char *tag, const Eigen::VectorXd &coeffs,
                const std::vector<double> &expectedRoots,
                double l, double u, double tol, double absTol)
{
    std::vector<double> expIn;
    for (size_t i = 0; i < expectedRoots.size(); ++i)
    {
        if (expectedRoots[i] > l && expectedRoots[i] < u)
        {
            expIn.push_back(expectedRoots[i]);
        }
    }
    std::sort(expIn.begin(), expIn.end());
    std::vector<double> expUniq;
    for (size_t i = 0; i < expIn.size(); ++i)
    {
        if (expUniq.empty() || std::fabs(expIn[i] - expUniq.back()) > 1e-12)
        {
            expUniq.push_back(expIn[i]);
        }
    }

    std::set<double> got = RootFinder::solvePolynomial(coeffs, l, u, tol, true);
    if (got.size() != expUniq.size())
    {
        std::fprintf(stderr, "FAIL [%s]: count got %zu expected %zu\n",
                     tag, got.size(), expUniq.size());
        ++g_failures;
        return;
    }

    size_t idx = 0;
    for (std::set<double>::const_iterator it = got.begin(); it != got.end(); ++it, ++idx)
    {
        double err = std::fabs(*it - expUniq[idx]);
        if (err > absTol || std::isnan(*it))
        {
            std::fprintf(stderr, "FAIL [%s]: root[%zu] got %.15g expected %.15g err=%.3e tol=%.3e\n",
                         tag, idx, *it, expUniq[idx], err, absTol);
            ++g_failures;
            return;
        }
    }
}

void checkCount(const char *tag, const Eigen::VectorXd &coeffs, double l, double r, int expected)
{
    int got = RootFinder::countRoots(coeffs, l, r);
    if (got != expected)
    {
        std::fprintf(stderr, "FAIL count [%s]: got %d expected %d\n", tag, got, expected);
        ++g_failures;
    }
}

} // namespace

int main()
{
    std::mt19937_64 rng(20261227ULL);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    // 1. Degrees 1..15 well-separated random distinct real roots (full & sub-interval)
    for (int deg = 1; deg <= 15; ++deg)
    {
        for (int trial = 0; trial < 15; ++trial)
        {
            std::vector<double> roots(deg);
            for (int i = 0; i < deg; ++i)
            {
                roots[i] = -10.0 + (20.0 * (i + 0.15 + 0.7 * u01(rng))) / deg;
            }
            double lead = ((trial & 1) == 0 ? 1.0 : -1.0) * (0.2 + 5.0 * u01(rng));
            Eigen::VectorXd p = makePoly(roots, std::vector<std::pair<double, double>>(), lead);
            char tag[64];
            std::snprintf(tag, sizeof(tag), "deg%d_t%d", deg, trial);
            double absTol = (deg <= 10) ? 1e-6 : 1e-3;
            checkRoots(tag, p, roots, -INFINITY, INFINITY, 1e-10, absTol);

            double lb = -4.321;
            double ub = 5.678;
            int expectedIn = 0;
            for (int i = 0; i < deg; ++i)
            {
                if (roots[i] > lb && roots[i] < ub)
                {
                    ++expectedIn;
                }
            }
            checkRoots(tag, p, roots, lb, ub, 1e-10, absTol);
            if (std::fabs(p(p.size() - 1)) > DBL_EPSILON)
            {
                checkCount(tag, p, lb, ub, expectedIn);
            }
        }
    }

    // 2. High degrees 16..30 using shifted Chebyshev nodes in (-1, 1.1) so p(0) != 0
    for (int deg = 16; deg <= 30; ++deg)
    {
        std::vector<double> roots(deg);
        for (int i = 0; i < deg; ++i)
        {
            roots[i] = std::cos((2.0 * i + 1.0) * M_PI / (2.0 * deg)) + 0.03;
        }
        Eigen::VectorXd p = makePoly(roots);
        char tag[64];
        std::snprintf(tag, sizeof(tag), "cheb_deg%d", deg);
        if (deg <= 20)
        {
            checkRoots(tag, p, roots, -2.0, 2.0, 1e-9, 1e-4);
        }
        int expectedSub = 0;
        for (int i = 0; i < deg; ++i)
        {
            if (roots[i] > -0.75 && roots[i] < 0.75)
            {
                ++expectedSub;
            }
        }
        if (deg <= 24)
        {
            checkCount(tag, p, -0.75, 0.75, expectedSub);
        }
        else
        {
            // Smoke check high degree 25..30 finishes cleanly with finite roots inside (-2, 2)
            std::set<double> rts = RootFinder::solvePolynomial(p, -2.0, 2.0, 1e-9);
            for (std::set<double>::const_iterator it = rts.begin(); it != rts.end(); ++it)
            {
                if (!std::isfinite(*it) || *it <= -2.0 || *it >= 2.0)
                {
                    std::fprintf(stderr, "FAIL [%s]: invalid root %g\n", tag, *it);
                    ++g_failures;
                }
            }
        }
    }

    // 3. Large roots [-5000, 5000] (upstream example scale)
    for (int trial = 0; trial < 30; ++trial)
    {
        std::vector<double> roots(8);
        for (int i = 0; i < 8; ++i)
        {
            roots[i] = (u01(rng) - 0.5) * 10000.0;
        }
        Eigen::VectorXd p = makePoly(roots);
        checkRoots("large_deg8", p, roots, -INFINITY, INFINITY, 1e-8, 1e-3);
    }

    // 4. Clustered roots
    {
        std::vector<double> r1 = {-2.0, 1.0, 1.001, 1.002, 4.0, 6.0};
        checkRoots("clustered_1e-3", makePoly(r1), r1, -10.0, 10.0, 1e-11, 1e-6);
    }

    // 5. Odd-multiplicity roots & one-sided positive/negative root sets
    {
        std::vector<double> rOdd = {-1.5, -1.5, -1.5, 2.0, 2.0, 2.0};
        checkRoots("odd_mult", makePoly(rOdd), rOdd, -10.0, 10.0, 1e-9, 1e-3);

        std::vector<double> rPos = {0.25, 1.5, 3.0, 7.5, 12.0, 25.0, 40.0};
        Eigen::VectorXd pPos = makePoly(rPos);
        checkRoots("all_pos", pPos, rPos, -INFINITY, INFINITY, 1e-10, 1e-5);
        checkRoots("all_pos_neg_int", pPos, rPos, -100.0, -0.1, 1e-10, 1e-5);

        std::vector<double> rNeg = {-40.0, -25.0, -12.0, -7.5, -3.0, -1.5, -0.25};
        Eigen::VectorXd pNeg = makePoly(rNeg);
        checkRoots("all_neg", pNeg, rNeg, -INFINITY, INFINITY, 1e-10, 1e-5);
        checkRoots("all_neg_pos_int", pNeg, rNeg, 0.1, 100.0, 1e-10, 1e-5);
    }

    // 6. Degenerate cases: leading zeros, trailing zeros, all zeros, constant, near-zero, scaling
    {
        Eigen::VectorXd z = Eigen::VectorXd::Zero(7);
        if (!RootFinder::solvePolynomial(z, -5.0, 5.0, 1e-8).empty())
        {
            std::fprintf(stderr, "FAIL all_zero finite interval\n");
            ++g_failures;
        }
        if (RootFinder::countRoots(z, -5.0, 5.0) != 0)
        {
            std::fprintf(stderr, "FAIL all_zero countRoots\n");
            ++g_failures;
        }

        Eigen::VectorXd c1(1);
        c1 << 3.5;
        checkRoots("const1", c1, std::vector<double>(), -10.0, 10.0, 1e-8, 1e-8);
        checkCount("const1", c1, -10.0, 10.0, 0);

        Eigen::VectorXd cLead(6);
        cLead << 0.0, 0.0, 0.0, 0.0, 0.0, 7.0;
        checkRoots("const_leadz", cLead, std::vector<double>(), -10.0, 10.0, 1e-8, 1e-8);
        checkCount("const_leadz", cLead, -10.0, 10.0, 0);

        Eigen::VectorXd core = makePoly({-3.0, -1.0, 0.5, 2.0, 4.0, 6.0});
        Eigen::VectorXd padded = Eigen::VectorXd::Zero(core.size() + 4);
        padded.segment(2, core.size()) = core;
        checkRoots("lead_trail_zero", padded, {-3.0, -1.0, 0.0, 0.5, 2.0, 4.0, 6.0}, -10.0, 10.0, 1e-9, 1e-6);

        std::vector<double> rNz = {-2.0, -1e-6, 1e-7, 1.5, 3.0, 5.0};
        checkRoots("near_zero", makePoly(rNz), rNz, -10.0, 10.0, 1e-11, 1e-8);

        checkRoots("huge_scale", core * 1e12, {-3.0, -1.0, 0.5, 2.0, 4.0, 6.0}, -10.0, 10.0, 1e-9, 1e-6);
        checkRoots("tiny_scale", core * 1e-10, {-3.0, -1.0, 0.5, 2.0, 4.0, 6.0}, -10.0, 10.0, 1e-9, 1e-6);

        Eigen::VectorXd pTinyRoot(7);
        pTinyRoot << 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1e-12;
        checkRoots("tiny_const_x6", pTinyRoot, {-1e-2, 1e-2}, -1.0, 1.0, 1e-12, 1e-9);
    }

    // 7. Midpoint root hit, out-of-bounds, no-real-root, and degree-drop Sturm sequence
    {
        Eigen::VectorXd pMid = makePoly({-2.0, 0.5, 1.0, 2.0, 4.0, 6.0});
        checkRoots("midpoint_hit", pMid, {0.5, 1.0, 2.0}, -1.0, 3.0, 1e-10, 1e-7);

        Eigen::VectorXd pNoReal = makePoly(std::vector<double>(),
                                           {{1.0, 1.0}, {-2.0, 0.5}, {0.0, 2.0}, {3.0, 1.5}});
        checkRoots("no_real_deg8", pNoReal, std::vector<double>(), -INFINITY, INFINITY, 1e-9, 1e-9);
        checkCount("no_real_deg8", pNoReal, -100.0, 100.0, 0);

        // Purely positive even polynomial: x^6 + x^4 + x^2 + 1
        Eigen::VectorXd pEvenPos(7);
        pEvenPos << 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0;
        checkRoots("even_pos_noreal", pEvenPos, std::vector<double>(), -INFINITY, INFINITY, 1e-9, 1e-9);
        checkCount("even_pos_noreal", pEvenPos, -100.0, 100.0, 0);

        Eigen::VectorXd pIn = makePoly({-2.0, -1.0, 0.5, 1.0, 2.0, 3.0});
        checkRoots("oob_right", pIn, std::vector<double>(), 100.0, 200.0, 1e-9, 1e-9);
        checkRoots("oob_left", pIn, std::vector<double>(), -200.0, -100.0, 1e-9, 1e-9);
        checkRoots("empty_int", pIn, std::vector<double>(), 5.0, 5.0, 1e-9, 1e-9);

        // Degree-drop Sturm sequence: x^6 + x^3 - 2 = (x - 1)(x^2 + x + 1)(x^3 + 2)
        Eigen::VectorXd pDrop(7);
        pDrop << 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, -2.0;
        checkRoots("deg_drop_x6", pDrop, {-std::cbrt(2.0), 1.0}, -10.0, 10.0, 1e-10, 1e-8);
        checkCount("deg_drop_x6", pDrop, -10.0, 10.0, 2);

        // Overflow-safe extreme evaluation points in countRoots
        checkCount("extreme_bounds", pIn, -1e100, 1e100, 6);
    }

    // 8. Closed-form cubic and quartic edge cases
    {
        Eigen::VectorXd cVert(4);
        cVert << 1.0, -3.0, -1.0, 3.0;
        checkRoots("cub_vert", cVert, {-1.0, 1.0, 3.0}, -10.0, 10.0, 1e-10, 1e-10);

        Eigen::VectorXd cDbl(4);
        cDbl << 1.0, -3.0, 0.0, 4.0;
        checkRoots("cub_dbl", cDbl, {-1.0, 2.0}, -10.0, 10.0, 1e-10, 1e-6);

        Eigen::VectorXd qBiq(5);
        qBiq << 1.0, 0.0, -5.0, 0.0, 4.0;
        checkRoots("quart_biq", qBiq, {-2.0, -1.0, 1.0, 2.0}, -10.0, 10.0, 1e-10, 1e-10);

        Eigen::VectorXd qQuad = makePoly({1.0, 1.0, 1.0, 1.0});
        checkRoots("quart_quad", qQuad, {1.0}, -10.0, 10.0, 1e-10, 1e-4);

        Eigen::VectorXd qNone = makePoly(std::vector<double>(), {{1.0, 2.0}, {-1.0, 1.0}});
        checkRoots("quart_none", qNone, std::vector<double>(), -10.0, 10.0, 1e-10, 1e-10);
    }

    // 9. polyConv, polySqr, polyVal consistency
    {
        for (int t = 0; t < 40; ++t)
        {
            int na = 1 + (t % 16);
            int nb = 1 + ((t * 5) % 16);
            Eigen::VectorXd a(na), b(nb);
            for (int i = 0; i < na; ++i) a(i) = (u01(rng) - 0.5) * 10.0;
            for (int i = 0; i < nb; ++i) b(i) = (u01(rng) - 0.5) * 10.0;

            Eigen::VectorXd cRef = polyMulRef(a, b);
            Eigen::VectorXd cGot = RootFinder::polyConv(a, b);
            if (cRef.size() != cGot.size() ||
                (cRef - cGot).cwiseAbs().maxCoeff() > 1e-12 * std::max(1.0, cRef.cwiseAbs().maxCoeff()))
            {
                std::fprintf(stderr, "FAIL polyConv t=%d\n", t);
                ++g_failures;
            }

            Eigen::VectorXd sRef = polyMulRef(a, a);
            Eigen::VectorXd sGot = RootFinder::polySqr(a);
            if (sRef.size() != sGot.size() ||
                (sRef - sGot).cwiseAbs().maxCoeff() > 1e-12 * std::max(1.0, sRef.cwiseAbs().maxCoeff()))
            {
                std::fprintf(stderr, "FAIL polySqr t=%d\n", t);
                ++g_failures;
            }

            const double xs[6] = {0.0, 1.0, -1.0, 0.37, -2.5, 4.0};
            for (int xi = 0; xi < 6; ++xi)
            {
                double vStable = RootFinder::polyVal(a, xs[xi], true);
                double vHorner = RootFinder::polyVal(a, xs[xi], false);
                double scale = std::max(1.0, std::fabs(vHorner));
                if (std::fabs(vStable - vHorner) > 1e-11 * scale)
                {
                    std::fprintf(stderr, "FAIL polyVal t=%d x=%g: stable=%.15g horner=%.15g\n",
                                 t, xs[xi], vStable, vHorner);
                    ++g_failures;
                }
            }
        }
    }

    // 10. Companion matrix mode smoke test
    {
        Eigen::VectorXd p = makePoly({-3.0, -1.0, 0.5, 2.0, 4.0, 6.0});
        std::set<double> rts = RootFinder::solvePolynomial(p, -10.0, 10.0, 1e-8, false);
        if (rts.size() != 6)
        {
            std::fprintf(stderr, "FAIL companion size=%zu expected 6\n", rts.size());
            ++g_failures;
        }
    }

    if (g_failures == 0)
    {
        std::printf("root_finder_test: ALL PASSED\n");
        return 0;
    }
    std::fprintf(stderr, "root_finder_test: %d FAILURES\n", g_failures);
    return 1;
}

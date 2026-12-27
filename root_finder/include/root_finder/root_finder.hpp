/*
    MIT License

    Copyright (c) 2020 Zhepei Wang (wangzhepei@live.com)

    Permission is hereby granted, free of charge, to any person obtaining a copy
    of this software and associated documentation files (the "Software"), to deal
    in the Software without restriction, including without limitation the rights
    to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
    copies of the Software, and to permit persons to whom the Software is
    furnished to do so, subject to the following conditions:

    The above copyright notice and this permission notice shall be included in all
    copies or substantial portions of the Software.

    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
    IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
    FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
    AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
    LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
    OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
    SOFTWARE.
*/

#ifndef ROOT_FINDER_HPP
#define ROOT_FINDER_HPP

#define _USE_MATH_DEFINES
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <set>
#include <Eigen/Eigen>

#if defined(__GNUC__) || defined(__clang__)
#define ROOT_FINDER_RESTRICT __restrict__
#elif defined(_MSC_VER)
#define ROOT_FINDER_RESTRICT __restrict
#else
#define ROOT_FINDER_RESTRICT
#endif

namespace RootFinderParam
{
constexpr size_t highestOrder = 64;
}

namespace RootFinderPriv
{

inline int polyModGeneral(const double *ROOT_FINDER_RESTRICT u,
                          const double *ROOT_FINDER_RESTRICT v,
                          double *ROOT_FINDER_RESTRICT r, int lu, int lv)
// General fallback for polyMod when deg(u) != deg(v) + 1 or deg(v) < 1
{
    int orderu = lu - 1;
    int orderv = lv - 1;

    memcpy(r, u, lu * sizeof(double));

    if (v[0] < 0.0)
    {
        for (int i = 0; i <= orderu - orderv; i++)
        {
            double ri = r[i];
            for (int j = 1; j <= orderv; j++)
            {
                r[i + j] += ri * v[j];
            }
        }
    }
    else
    {
        for (int i = 0; i <= orderu - orderv; i++)
        {
            double ri = r[i];
            for (int j = 1; j <= orderv; j++)
            {
                r[i + j] -= ri * v[j];
            }
        }
    }

    int k = orderv - 1;
    while (k >= 0 && fabs(r[orderu - k]) < DBL_EPSILON)
    {
        r[orderu - k] = 0.0;
        k--;
    }

    return (k <= 0) ? 1 : (k + 1);
}

inline int polyMod(double *u, double *v, double *r, int lu, int lv)
// Modulus of u(x)/v(x)
// The leading coefficient of v, i.e., v[0], must be 1.0 or -1.0
// The length of u, v, and r are lu, lv, and lu, respectively
{
    int orderu = lu - 1;
    int orderv = lv - 1;

    if (orderu == orderv + 1 && orderv >= 1)
    {
        double s = (v[0] < 0.0) ? -1.0 : 1.0;
        double q0 = u[0] * s;
        double q1 = (u[1] - q0 * v[1]) * s;
        for (int j = 2; j < orderu; j++)
        {
            r[j] = u[j] - q0 * v[j] - q1 * v[j - 1];
        }
        r[orderu] = u[orderu] - q1 * v[orderu - 1];

        int k = orderv - 1;
        while (k >= 0 && fabs(r[orderu - k]) < DBL_EPSILON)
        {
            r[orderu - k] = 0.0;
            k--;
        }
        return (k <= 0) ? 1 : (k + 1);
    }

    return polyModGeneral(u, v, r, lu, lv);
}

inline double polyEval(const double *p, int len, double x)
// Evaluate the polynomial p(x), which has len coefficients
// Note: Horner scheme should not be employed here !!!
// Horner scheme has bad numerical stability despite of its efficiency.
// These errors are particularly troublesome for root-finding algorithms.
// When the polynomial is evaluated near a zero, catastrophic
// cancellation (subtracting two nearby numbers) is guaranteed to occur.
// Therefore, Horner scheme may slow down some root-finding algorithms.
{
    double retVal = 0.0;

    if (len > 0)
    {
        if (fabs(x) < DBL_EPSILON)
        {
            retVal = p[len - 1];
        }
        else if (x == 1.0)
        {
            for (int i = len - 1; i >= 0; i--)
            {
                retVal += p[i];
            }
        }
        else
        {
            double x2 = x * x;
            double xe = 1.0;
            double xo = x;
            double se = 0.0;
            double so = 0.0;
            int i = len - 1;
            for (; i >= 1; i -= 2)
            {
                se += p[i] * xe;
                so += p[i - 1] * xo;
                xe *= x2;
                xo *= x2;
            }
            if (i == 0)
            {
                se += p[0] * xe;
            }
            retVal = se + so;
        }
    }

    return retVal;
}

inline void polyEvalAndDeri(const double *ROOT_FINDER_RESTRICT p,
                            const double *ROOT_FINDER_RESTRICT dp,
                            int len, double x, double &f, double &df)
// Simultaneously evaluate p(x) (length len >= 2) and p'(x) (length len - 1)
// sharing powers of x while preserving direct power-sum evaluation order.
{
    double x2 = x * x;
    double xe = 1.0;
    double xo = x;
    double fe = 0.0;
    double fo = 0.0;
    double de = 0.0;
    double do_ = 0.0;
    int i = len - 1;
    for (; i >= 2; i -= 2)
    {
        fe += p[i] * xe;
        fo += p[i - 1] * xo;
        de += dp[i - 1] * xe;
        do_ += dp[i - 2] * xo;
        xe *= x2;
        xo *= x2;
    }
    if (i == 1)
    {
        fe += p[1] * xe;
        fo += p[0] * xo;
        de += dp[0] * xe;
    }
    else
    {
        fe += p[0] * xe;
    }
    f = fe + fo;
    df = de + do_;
}

inline double fillReversePowers(double *ROOT_FINDER_RESTRICT xp, int len, double x)
// Fill xp[len - 1 - k] = x^k for k = 0..len-1 using register-carried powers
// and return xp[0] = x^(len - 1) directly in a register.
{
    double pe = 1.0;
    xp[len - 1] = pe;
    if (len == 1)
    {
        return pe;
    }
    double po = x;
    xp[len - 2] = po;
    double x2 = x * x;
    int k = len - 3;
    for (; k >= 1; k -= 2)
    {
        pe *= x2;
        po *= x2;
        xp[k] = pe;
        xp[k - 1] = po;
    }
    if (k == 0)
    {
        pe *= x2;
        xp[0] = pe;
        return pe;
    }
    return po;
}

inline void fillForwardPowers(double *ROOT_FINDER_RESTRICT xp, int len, double x)
// Fill xp[k] = x^k for k = 0..len-1 using register-carried powers.
{
    double pe = 1.0;
    xp[0] = pe;
    if (len > 1)
    {
        double po = x;
        xp[1] = po;
        double x2 = x * x;
        int k = 2;
        for (; k + 1 < len; k += 2)
        {
            pe *= x2;
            po *= x2;
            xp[k] = pe;
            xp[k + 1] = po;
        }
        if (k < len)
        {
            xp[k] = pe * x2;
        }
    }
}

inline int ceilLog2Times4(double aval)
// Rigorous integer upper bound on 4 * log2(aval) for any finite positive IEEE-754 double.
{
    uint64_t bits;
    memcpy(&bits, &aval, sizeof(bits));
    int exp = (int)((bits >> 52) & 0x7ff);
    if (exp == 0)
    {
        // Subnormal: aval < 2^(-1022)
        return -4088;
    }
    int top3 = (int)((bits >> 49) & 7);
    static const int tbl[8] = {1, 2, 2, 3, 3, 4, 4, 4};
    return 4 * (exp - 1023) + tbl[top3];
}

inline double fujiwaraScaleFromQ(int q)
// Return 2.001 * 2^(q / 4.0). The 2.001 factor ensures sum_{k>=1} (1/2.001)^k < 0.9991 < 1,
// so the resulting bound strictly separates all roots from the boundary even at degree 64.
{
    int e = (q >= 0) ? (q >> 2) : -(((-q) + 3) >> 2);
    int r = q - 4 * e; // 0..3
    static const double frac[4] = {
        2.001 * 1.0,
        2.001 * 1.1892071150027210667,
        2.001 * 1.4142135623730950488,
        2.001 * 1.6817928305074290861};
    if (e >= -1000 && e <= 1000)
    {
        uint64_t scaleBits = ((uint64_t)(e + 1023)) << 52;
        double scale;
        memcpy(&scale, &scaleBits, sizeof(scale));
        return frac[r] * scale;
    }
    return std::ldexp(frac[r], e);
}

inline int solveCubArray(double a, double b, double c, double d, double *out)
// Calculate all real roots of a*x^3 + b*x^2 + c*x + d = 0 into out[0..count-1]
{
    int count = 0;

    constexpr double cos120 = -0.50;
    constexpr double sin120 = 0.866025403784438646764;

    if (fabs(d) < DBL_EPSILON)
    {
        // First solution is x = 0
        out[count++] = 0.0;

        // Converting to a quadratic equation
        d = c;
        c = b;
        b = a;
        a = 0.0;
    }

    if (fabs(a) < DBL_EPSILON)
    {
        if (fabs(b) < DBL_EPSILON)
        {
            // Linear equation
            if (fabs(c) > DBL_EPSILON)
                out[count++] = -d / c;
        }
        else
        {
            // Quadratic equation
            double discriminant = c * c - 4.0 * b * d;
            if (discriminant >= 0.0)
            {
                double inv2b = 1.0 / (2.0 * b);
                double y = sqrt(discriminant);
                out[count++] = (-c + y) * inv2b;
                out[count++] = (-c - y) * inv2b;
            }
        }
    }
    else
    {
        // Cubic equation
        double inva = 1.0 / a;
        double invaa = inva * inva;
        double bb = b * b;
        double bover3a = b * (1.0 / 3.0) * inva;
        double p = (3.0 * a * c - bb) * (1.0 / 3.0) * invaa;
        double halfq = (2.0 * bb * b - 9.0 * a * b * c + 27.0 * a * a * d) * (0.5 / 27.0) * invaa * inva;
        double yy = p * p * p / 27.0 + halfq * halfq;

        if (yy > DBL_EPSILON)
        {
            // Sqrt is positive: one real solution
            double y = sqrt(yy);
            double uuu = -halfq + y;
            double vvv = -halfq - y;
            double www = fabs(uuu) > fabs(vvv) ? uuu : vvv;
            double w = std::cbrt(www);
            out[count++] = w - p / (3.0 * w) - bover3a;
        }
        else if (yy < -DBL_EPSILON)
        {
            // Sqrt is negative: three real solutions
            double x = -halfq;
            double y = sqrt(-yy);
            double theta;
            // Convert to polar form; since x^2 - yy = -p^3/27, cbrt(r) = sqrt(-p/3)
            if (fabs(x) > DBL_EPSILON)
            {
                theta = (x > 0.0) ? atan(y / x) : (atan(y / x) + M_PI);
            }
            else
            {
                // Vertical line
                theta = M_PI / 2.0;
            }
            theta *= (1.0 / 3.0);
            double r = sqrt(-p * (1.0 / 3.0));
            // Convert to complex coordinate
            double ux = cos(theta) * r;
            double uyi = sin(theta) * r;
            // First solution
            out[count++] = ux + ux - bover3a;
            // Second solution, rotate +120 degrees
            out[count++] = 2.0 * (ux * cos120 - uyi * sin120) - bover3a;
            // Third solution, rotate -120 degrees
            out[count++] = 2.0 * (ux * cos120 + uyi * sin120) - bover3a;
        }
        else
        {
            // Sqrt is zero: two real solutions
            double w = std::cbrt(-halfq);
            // First solution
            out[count++] = w + w - bover3a;
            // Second solution, rotate +120 degrees
            out[count++] = 2.0 * w * cos120 - bover3a;
        }
    }
    return count;
}

inline std::set<double> solveCub(double a, double b, double c, double d)
// Calculate all roots of a*x^3 + b*x^2 + c*x + d = 0
{
    double out[3];
    int count = solveCubArray(a, b, c, d, out);
    std::set<double> roots;
    for (int i = 0; i < count; i++)
    {
        roots.insert(out[i]);
    }
    return roots;
}

inline int solveResolvent(double *x, double a, double b, double c)
// Solve resolvent eqaution of corresponding Quartic equation
// The input x must be of length 3
// Number of zeros are returned
{
    constexpr double sin120 = 0.866025403784438646764;
    double a2 = a * a;
    double q = (a2 - 3.0 * b) * (1.0 / 9.0);
    double r = (a * (2.0 * a2 - 9.0 * b) + 27.0 * c) * (1.0 / 54.0);
    double r2 = r * r;
    double q3 = q * q * q;
    double A, B;
    if (r2 < q3)
    {
        double sq = sqrt(q);
        double t = r / (q * sq);
        if (t < -1.0)
        {
            t = -1.0;
        }
        if (t > 1.0)
        {
            t = 1.0;
        }
        double phi = acos(t) * (1.0 / 3.0);
        double cphi = cos(phi);
        double sphi = sin(phi);
        a *= (1.0 / 3.0);
        q = -2.0 * sq;
        x[0] = q * cphi - a;
        x[1] = q * (-0.5 * cphi - sin120 * sphi) - a;
        x[2] = q * (-0.5 * cphi + sin120 * sphi) - a;
        return 3;
    }
    else
    {
        A = -std::cbrt(fabs(r) + sqrt(r2 - q3));
        if (r < 0.0)
        {
            A = -A;
        }
        B = (0.0 == A ? 0.0 : q / A);

        a *= (1.0 / 3.0);
        x[0] = (A + B) - a;
        x[1] = -0.5 * (A + B) - a;
        x[2] = sin120 * (A - B);
        if (fabs(x[2]) < DBL_EPSILON)
        {
            x[2] = x[1];
            return 2;
        }

        return 1;
    }
}

inline int solveQuartMonicArray(double a, double b, double c, double d, double *out)
// Calculate all real roots of the monic quartic equation:
// x^4 + a*x^3 + b*x^2 + c*x + d = 0 into out[0..count-1]
{
    int count = 0;

    double a3 = -b;
    double b3 = a * c - 4.0 * d;
    double c3 = -a * a * d - c * c + 4.0 * b * d;

    // Solve the resolvent: y^3 - b*y^2 + (ac - 4*d)*y - a^2*d - c^2 + 4*b*d = 0
    double x3[3];
    int iZeroes = solveResolvent(x3, a3, b3, c3);

    double q1, q2, p1, p2, D, sqrtD, y;

    y = x3[0];
    // Choosing Y with maximal absolute value.
    if (iZeroes != 1)
    {
        if (fabs(x3[1]) > fabs(y))
        {
            y = x3[1];
        }
        if (fabs(x3[2]) > fabs(y))
        {
            y = x3[2];
        }
    }

    // h1 + h2 = y && h1*h2 = d  <=>  h^2 - y*h + d = 0    (h === q)

    D = y * y - 4.0 * d;
    if (fabs(D) < DBL_EPSILON) // In other words: D == 0
    {
        q1 = q2 = y * 0.5;
        // g1 + g2 = a && g1 + g2 = b - y   <=>   g^2 - a*g + b - y = 0    (p === g)
        D = a * a - 4.0 * (b - y);
        if (fabs(D) < DBL_EPSILON) // In other words: D == 0
        {
            p1 = p2 = a * 0.5;
        }
        else
        {
            sqrtD = sqrt(D);
            p1 = (a + sqrtD) * 0.5;
            p2 = (a - sqrtD) * 0.5;
        }
    }
    else
    {
        sqrtD = sqrt(D);
        q1 = (y + sqrtD) * 0.5;
        q2 = (y - sqrtD) * 0.5;
        // g1 + g2 = a && g1*h2 + g2*h1 = c   ( && g === p )  Krammer
        p1 = (a * q1 - c) / sqrtD;
        p2 = a - p1;
    }

    // Solve the quadratic equation: x^2 + p1*x + q1 = 0
    D = p1 * p1 - 4.0 * q1;
    if (fabs(D) < DBL_EPSILON)
    {
        out[count++] = -p1 * 0.5;
    }
    else if (D > 0.0)
    {
        sqrtD = sqrt(D);
        out[count++] = (-p1 + sqrtD) * 0.5;
        out[count++] = (-p1 - sqrtD) * 0.5;
    }

    // Solve the quadratic equation: x^2 + p2*x + q2 = 0
    D = p2 * p2 - 4.0 * q2;
    if (fabs(D) < DBL_EPSILON)
    {
        out[count++] = -p2 * 0.5;
    }
    else if (D > 0.0)
    {
        sqrtD = sqrt(D);
        out[count++] = (-p2 + sqrtD) * 0.5;
        out[count++] = (-p2 - sqrtD) * 0.5;
    }

    return count;
}

inline std::set<double> solveQuartMonic(double a, double b, double c, double d)
// Calculate all roots of the monic quartic equation:
// x^4 + a*x^3 + b*x^2 + c*x +d = 0
{
    double out[4];
    int count = solveQuartMonicArray(a, b, c, d, out);
    std::set<double> roots;
    for (int i = 0; i < count; i++)
    {
        roots.insert(out[i]);
    }
    return roots;
}

inline int solveQuartArray(double a, double b, double c, double d, double e, double *out)
{
    if (fabs(a) < DBL_EPSILON)
    {
        return solveCubArray(b, c, d, e, out);
    }
    else
    {
        double inva = 1.0 / a;
        return solveQuartMonicArray(b * inva, c * inva, d * inva, e * inva, out);
    }
}

inline std::set<double> solveQuart(double a, double b, double c, double d, double e)
// Calculate the quartic equation: a*x^4 + b*x^3 + c*x^2 + d*x + e = 0
// All coefficients can be zero
{
    double out[4];
    int count = solveQuartArray(a, b, c, d, e, out);
    std::set<double> roots;
    for (int i = 0; i < count; i++)
    {
        roots.insert(out[i]);
    }
    return roots;
}

inline std::set<double> eigenSolveRealRoots(const Eigen::VectorXd &coeffs, double lbound, double ubound, double tol)
// Calculate roots of coeffs(x) inside (lbound, rbound) by computing eigen values of its companion matrix
// Complex roots with magnitude of imaginary part less than tol are considered real
{
    std::set<double> rts;

    int order = (int)coeffs.size() - 1;
    Eigen::VectorXd monicCoeffs(order + 1);
    monicCoeffs << 1.0, coeffs.tail(order) / coeffs(0);

    Eigen::MatrixXd companionMat(order, order);
    companionMat.setZero();
    companionMat(0, order - 1) = -monicCoeffs(order);
    for (int i = 1; i < order; i++)
    {
        companionMat(i, i - 1) = 1.0;
        companionMat(i, order - 1) = -monicCoeffs(order - i);
    }
    Eigen::VectorXcd eivals = companionMat.eigenvalues();
    double real;
    int eivalsNum = eivals.size();
    for (int i = 0; i < eivalsNum; i++)
    {
        real = eivals(i).real();
        if (eivals(i).imag() < tol && real > lbound && real < ubound)
            rts.insert(real);
    }

    return rts;
}

inline int numSignVarOverflow(double x, const double *sturmSeqs, const int *szSeq,
                              int len, int num, double *xp, double &f0)
// Overflow-safe fallback when x^(len - 1) is non-finite: evaluate p(x) / x^(sz - 1)
// using powers of 1/x and restore the sign of x^(sz - 1).
{
    double invx = 1.0 / x;
    fillForwardPowers(xp, len, invx);

    int signVar = 0;
    double lasty = 0.0;
    for (int i = 0; i < num; i++)
    {
        int sz = szSeq[i];
        const double *p = sturmSeqs + (i + 1) * len - sz;
        double y = 0.0;
        for (int j = 0; j < sz; j++)
        {
            y += p[j] * xp[j];
        }
        if (x < 0.0 && ((sz & 1) == 0))
        {
            y = -y;
        }
        if (i == 0)
        {
            f0 = y;
        }
        else
        {
            signVar += (int)(lasty == 0.0 || lasty * y < 0.0);
        }
        lasty = y;
    }
    return signVar;
}

inline void evalFourRows(const double *ROOT_FINDER_RESTRICT r0,
                         const double *ROOT_FINDER_RESTRICT r1,
                         const double *ROOT_FINDER_RESTRICT r2,
                         const double *ROOT_FINDER_RESTRICT r3,
                         const double *ROOT_FINDER_RESTRICT xp,
                         int j0, int len,
                         double &y0, double &y1, double &y2, double &y3)
// Evaluate 4 Sturm rows over [j0, len) sharing xp[j] loads across 4 independent accumulators.
{
    double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
    for (int j = j0; j < len; j++)
    {
        double xj = xp[j];
        a0 += r0[j] * xj;
        a1 += r1[j] * xj;
        a2 += r2[j] * xj;
        a3 += r3[j] * xj;
    }
    y0 = a0;
    y1 = a1;
    y2 = a2;
    y3 = a3;
}

inline int numSignVarZeroPadded(const double *ROOT_FINDER_RESTRICT sturmSeqs,
                                const int *ROOT_FINDER_RESTRICT szSeq,
                                int len, int num, double x,
                                double *ROOT_FINDER_RESTRICT xp, double &f0)
// Fast Sturm sign-variation evaluation on left-zero-padded rows of stride `len`.
{
    double xp0 = fillReversePowers(xp, len, x);
    if (!std::isfinite(xp0))
    {
        return numSignVarOverflow(x, sturmSeqs, szSeq, len, num, xp, f0);
    }

    int signVar = 0;
    double lasty = 0.0;
    int i = 0;

    if (num >= 4)
    {
        double y0, y1, y2, y3;
        evalFourRows(sturmSeqs, sturmSeqs + len, sturmSeqs + 2 * len, sturmSeqs + 3 * len,
                     xp, 0, len, y0, y1, y2, y3);
        f0 = y0;
        signVar += (int)(y0 == 0.0 || y0 * y1 < 0.0);
        signVar += (int)(y1 == 0.0 || y1 * y2 < 0.0);
        signVar += (int)(y2 == 0.0 || y2 * y3 < 0.0);
        lasty = y3;
        i = 4;

        for (; i + 3 < num; i += 4)
        {
            const double *p0 = sturmSeqs + i * len;
            double a0, a1, a2, a3;
            evalFourRows(p0, p0 + len, p0 + 2 * len, p0 + 3 * len,
                         xp, len - szSeq[i], len, a0, a1, a2, a3);
            signVar += (int)(lasty == 0.0 || lasty * a0 < 0.0);
            signVar += (int)(a0 == 0.0 || a0 * a1 < 0.0);
            signVar += (int)(a1 == 0.0 || a1 * a2 < 0.0);
            signVar += (int)(a2 == 0.0 || a2 * a3 < 0.0);
            lasty = a3;
        }
    }

    for (; i < num; i++)
    {
        int sz = szSeq[i];
        const double *row = sturmSeqs + i * len;
        double y;
        if (sz == 1)
        {
            y = row[len - 1];
        }
        else if (sz == 2)
        {
            y = row[len - 2] * x + row[len - 1];
        }
        else
        {
            double s0 = 0.0, s1 = 0.0;
            int j = len - sz;
            for (; j + 1 < len; j += 2)
            {
                s0 += row[j] * xp[j];
                s1 += row[j + 1] * xp[j + 1];
            }
            y = (j < len) ? (s0 + s1 + row[j] * xp[j]) : (s0 + s1);
        }

        if (i == 0)
        {
            f0 = y;
        }
        else
        {
            signVar += (int)(lasty == 0.0 || lasty * y < 0.0);
        }
        lasty = y;
    }

    return signVar;
}

inline int numSignVarAtZero(const double *sturmSeqs, int len, int num)
// Sign variations at x = 0: directly read the constant term of each Sturm row.
{
    int signVar = 0;
    double lasty = sturmSeqs[len - 1];
    for (int i = 1; i < num; i++)
    {
        double y = sturmSeqs[(i + 1) * len - 1];
        signVar += (int)(lasty == 0.0 || lasty * y < 0.0);
        lasty = y;
    }
    return signVar;
}

inline int countSignVarDiffTwoPointsOverflow(const double *sturmSeqs, const int *szSeq,
                                             int len, int num, double l, double r,
                                             double *xpl, double *xpr,
                                             bool lFinite, bool rFinite)
{
    double fl = 0.0, fr = 0.0;
    int lnv = lFinite ? numSignVarZeroPadded(sturmSeqs, szSeq, len, num, l, xpl, fl)
                      : numSignVarOverflow(l, sturmSeqs, szSeq, len, num, xpl, fl);
    int rnv = rFinite ? numSignVarZeroPadded(sturmSeqs, szSeq, len, num, r, xpr, fr)
                      : numSignVarOverflow(r, sturmSeqs, szSeq, len, num, xpr, fr);
    return lnv - rnv;
}

inline void evalTwoRowsTwoPoints(const double *ROOT_FINDER_RESTRICT r0,
                                 const double *ROOT_FINDER_RESTRICT r1,
                                 const double *ROOT_FINDER_RESTRICT xpl,
                                 const double *ROOT_FINDER_RESTRICT xpr,
                                 int j0, int len,
                                 double &y0l, double &y0r, double &y1l, double &y1r)
{
    double a0l = 0.0, a0r = 0.0, a1l = 0.0, a1r = 0.0;
    for (int j = j0; j < len; j++)
    {
        double xl = xpl[j];
        double xr = xpr[j];
        double c0 = r0[j];
        double c1 = r1[j];
        a0l += c0 * xl;
        a0r += c0 * xr;
        a1l += c1 * xl;
        a1r += c1 * xr;
    }
    y0l = a0l;
    y0r = a0r;
    y1l = a1l;
    y1r = a1r;
}

inline int countSignVarDiffTwoPoints(const double *ROOT_FINDER_RESTRICT sturmSeqs,
                                     const int *ROOT_FINDER_RESTRICT szSeq,
                                     int len, int num, double l, double r,
                                     double *ROOT_FINDER_RESTRICT xpl,
                                     double *ROOT_FINDER_RESTRICT xpr)
// Single-pass computation of V(l) - V(r) for countRoots, loading each Sturm row once.
{
    double xpl0 = fillReversePowers(xpl, len, l);
    double xpr0 = fillReversePowers(xpr, len, r);
    bool lFin = std::isfinite(xpl0);
    bool rFin = std::isfinite(xpr0);
    if (!lFin || !rFin)
    {
        return countSignVarDiffTwoPointsOverflow(sturmSeqs, szSeq, len, num, l, r, xpl, xpr, lFin, rFin);
    }

    int diff = 0;
    double lastyl = 0.0, lastyr = 0.0;
    int i = 0;

    if (num >= 2)
    {
        double y0l, y0r, y1l, y1r;
        evalTwoRowsTwoPoints(sturmSeqs, sturmSeqs + len, xpl, xpr, 0, len, y0l, y0r, y1l, y1r);
        diff += (int)(y0l == 0.0 || y0l * y1l < 0.0) - (int)(y0r == 0.0 || y0r * y1r < 0.0);
        lastyl = y1l;
        lastyr = y1r;
        i = 2;

        for (; i + 1 < num; i += 2)
        {
            const double *p0 = sturmSeqs + i * len;
            double a0l, a0r, a1l, a1r;
            evalTwoRowsTwoPoints(p0, p0 + len, xpl, xpr, len - szSeq[i], len, a0l, a0r, a1l, a1r);
            diff += (int)(lastyl == 0.0 || lastyl * a0l < 0.0) - (int)(lastyr == 0.0 || lastyr * a0r < 0.0);
            diff += (int)(a0l == 0.0 || a0l * a1l < 0.0) - (int)(a0r == 0.0 || a0r * a1r < 0.0);
            lastyl = a1l;
            lastyr = a1r;
        }
    }

    for (; i < num; i++)
    {
        int sz = szSeq[i];
        const double *row = sturmSeqs + i * len;
        double yl, yr;
        if (sz == 1)
        {
            yl = yr = row[len - 1];
        }
        else
        {
            yl = 0.0;
            yr = 0.0;
            for (int j = len - sz; j < len; j++)
            {
                double c = row[j];
                yl += c * xpl[j];
                yr += c * xpr[j];
            }
        }
        if (i > 0)
        {
            diff += (int)(lastyl == 0.0 || lastyl * yl < 0.0) - (int)(lastyr == 0.0 || lastyr * yr < 0.0);
        }
        lastyl = yl;
        lastyr = yr;
    }

    return diff;
}

inline double numSignVar(double x, double **sturmSeqs, int *szSeq, int len)
// Calculate the number of sign variations of the Sturm sequences at x
// The i-th sequence with size szSeq[i] stored in sturmSeqs[i][], 0 <= i < len
{
    double y, lasty;
    int signVar = 0;
    lasty = polyEval(sturmSeqs[0], szSeq[0], x);
    for (int i = 1; i < len; i++)
    {
        y = polyEval(sturmSeqs[i], szSeq[i], x);
        signVar += (int)(lasty == 0.0 || lasty * y < 0.0);
        lasty = y;
    }

    return signVar;
};

inline void polyDeri(double *coeffs, double *dcoeffs, int len)
// Calculate the derivative poly coefficients of a given poly
{
    int horder = len - 1;
    for (int i = 0; i < horder; i++)
    {
        dcoeffs[i] = (horder - i) * coeffs[i];
    }
    return;
}

template <typename F, typename DF>
inline double safeNewton(const F &func, const DF &dfunc,
                         const double &l, const double &h,
                         const double &tol, const int &maxIts)
// Safe Newton Method
// Requirements: f(l)*f(h)<=0
{
    double xh, xl;
    double fl = func(l);
    double fh = func(h);
    if (fl == 0.0)
    {
        return l;
    }
    if (fh == 0.0)
    {
        return h;
    }
    if (fl < 0.0)
    {
        xl = l;
        xh = h;
    }
    else
    {
        xh = l;
        xl = h;
    }

    double rts = 0.5 * (xl + xh);
    double dxold = fabs(xh - xl);
    double dx = dxold;
    double f = func(rts);
    double df = dfunc(rts);
    double temp;
    for (int j = 0; j < maxIts; j++)
    {
        if ((((rts - xh) * df - f) * ((rts - xl) * df - f) > 0.0) ||
            (fabs(2.0 * f) > fabs(dxold * df)))
        {
            dxold = dx;
            dx = 0.5 * (xh - xl);
            rts = xl + dx;
            if (xl == rts)
            {
                break;
            }
        }
        else
        {
            dxold = dx;
            dx = f / df;
            temp = rts;
            rts -= dx;
            if (temp == rts)
            {
                break;
            }
        }

        if (fabs(dx) < tol)
        {
            break;
        }

        f = func(rts);
        df = dfunc(rts);
        bool neg = (f < 0.0);
        xl = neg ? rts : xl;
        xh = neg ? xh : rts;
    }

    return rts;
}

inline double safeNewtonPoly(const double *ROOT_FINDER_RESTRICT coeffs,
                             const double *ROOT_FINDER_RESTRICT dcoeffs,
                             int numCoeffs, double l, double h, double fl, double fh,
                             double tol, int maxIts)
// Safe Newton Method specialized for polynomials using pre-evaluated bracket signs
// and fused p(x), p'(x) evaluation.
{
    if (fl == 0.0)
    {
        return l;
    }
    if (fh == 0.0)
    {
        return h;
    }

    double xl = (fl < 0.0) ? l : h;
    double xh = (fl < 0.0) ? h : l;

    double rts = 0.5 * (xl + xh);
    double dxold = fabs(xh - xl);
    if (dxold < tol)
    {
        return rts;
    }
    double dx = dxold;
    double f, df;
    polyEvalAndDeri(coeffs, dcoeffs, numCoeffs, rts, f, df);

    for (int j = 0; j < maxIts; j++)
    {
        if ((((rts - xh) * df - f) * ((rts - xl) * df - f) > 0.0) ||
            (fabs(2.0 * f) > fabs(dxold * df)))
        {
            dxold = dx;
            dx = 0.5 * (xh - xl);
            rts = xl + dx;
            if (xl == rts)
            {
                break;
            }
        }
        else
        {
            dxold = dx;
            dx = f / df;
            double temp = rts;
            rts -= dx;
            if (temp == rts)
            {
                break;
            }
        }

        if (fabs(dx) < tol)
        {
            break;
        }

        polyEvalAndDeri(coeffs, dcoeffs, numCoeffs, rts, f, df);
        if (f == 0.0)
        {
            break;
        }
        bool neg = (f < 0.0);
        xl = neg ? rts : xl;
        xh = neg ? xh : rts;
    }

    return rts;
}

inline double shrinkInterval(double *coeffs, int numCoeffs, double lbound, double ubound, double tol)
// Calculate a single zero of poly coeffs(x) inside [lbound, ubound]
// Requirements: coeffs(lbound)*coeffs(ubound) < 0, lbound < ubound
{
    double stackDcoeffs[RootFinderParam::highestOrder];
    double *dcoeffs = (numCoeffs - 1 <= (int)RootFinderParam::highestOrder)
                          ? stackDcoeffs
                          : new double[numCoeffs - 1];
    polyDeri(coeffs, dcoeffs, numCoeffs);
    constexpr int maxDblIts = 128;
    double fl = polyEval(coeffs, numCoeffs, lbound);
    double fh = polyEval(coeffs, numCoeffs, ubound);
    double rts = safeNewtonPoly(coeffs, dcoeffs, numCoeffs, lbound, ubound, fl, fh, tol, maxDblIts);
    if (dcoeffs != stackDcoeffs)
    {
        delete[] dcoeffs;
    }
    return rts;
}

inline void recurIsolateFast(double l, double r, double fl, double fr, int lnv, int rnv,
                             double tol, double *sturmSeqs, const int *szSeq, int len, int num,
                             const double *dcoeffs0, double *xp, std::set<double> &rts)
{
    int nrts = lnv - rnv;
    double fm = 0.0;
    double m = 0.5 * (l + r);

    if (nrts == 0)
    {
        return;
    }
    else if (nrts == 1)
    {
        if ((fl < 0.0) ? (fr > 0.0) : (fl > 0.0 && fr < 0.0))
        {
            constexpr int maxDblIts = 128;
            rts.insert(rts.end(),
                       safeNewtonPoly(sturmSeqs, dcoeffs0, len, l, r, fl, fr, tol, maxDblIts));
            return;
        }
        else
        {
            // Bisect when none of above works (even-multiplicity root)
            int maxDblIts = 128;

            for (int i = 0; i < maxDblIts; i++)
            {
                if ((fl < 0.0) ? (fr > 0.0) : (fl > 0.0 && fr < 0.0))
                {
                    rts.insert(rts.end(), shrinkInterval(sturmSeqs + len + 1, szSeq[1], l, r, tol));
                    return;
                }

                m = 0.5 * (l + r);
                if (fabs(r - l) < tol)
                {
                    rts.insert(rts.end(), m);
                    return;
                }

                int mnv = numSignVarZeroPadded(sturmSeqs, szSeq, len, num, m, xp, fm);
                if (fm == 0.0)
                {
                    rts.insert(rts.end(), m);
                    return;
                }
                else
                {
                    if (lnv == mnv)
                    {
                        l = m;
                        fl = fm;
                    }
                    else
                    {
                        r = m;
                        fr = fm;
                    }
                }
            }

            rts.insert(rts.end(), m);
            return;
        }
    }
    else if (nrts > 1)
    {
        // More than one root exists in the interval
        int maxDblIts = 128;

        int mnv;
        int bias = 0;
        bool biased = false;
        for (int i = 0; i < maxDblIts; i++)
        {
            bias = biased ? bias : 0;
            if (!biased)
            {
                m = 0.5 * (l + r);
            }
            else
            {
                m = std::ldexp(r - l, -(bias + 1)) + l;
                biased = false;
            }

            if (fabs(r - l) < tol)
            {
                rts.insert(rts.end(), m);
                return;
            }

            mnv = numSignVarZeroPadded(sturmSeqs, szSeq, len, num, m, xp, fm);
            if (fm == 0.0)
            {
                bias++;
                biased = true;
            }
            else if (lnv != mnv && rnv != mnv)
            {
                recurIsolateFast(l, m, fl, fm, lnv, mnv, tol, sturmSeqs, szSeq, len, num, dcoeffs0, xp, rts);
                recurIsolateFast(m, r, fm, fr, mnv, rnv, tol, sturmSeqs, szSeq, len, num, dcoeffs0, xp, rts);
                return;
            }
            else if (lnv == mnv)
            {
                l = m;
                fl = fm;
            }
            else
            {
                r = m;
                fr = fm;
            }
        }

        rts.insert(rts.end(), m);
        return;
    }
}

inline void recurIsolate(double l, double r, double fl, double fr, int lnv, int rnv,
                         double tol, double **sturmSeqs, int *szSeq, int len,
                         std::set<double> &rts)
// Isolate all roots of sturmSeqs[0](x) inside interval (l, r) recursively and store them in rts
// Requirements: fl := sturmSeqs[0](l) != 0, fr := sturmSeqs[0](r) != 0, l < r,
//               lnv != rnv, lnv = numSignVar(l), rnv = numSignVar(r)
//               sturmSeqs[0](x) must have at least one root inside (l, r)
{
    int maxSz = szSeq[0];
    double padded[(RootFinderParam::highestOrder + 1) * (RootFinderParam::highestOrder + 1)];
    double dcoeffs0[RootFinderParam::highestOrder];
    double xp[RootFinderParam::highestOrder + 1];
    polyDeri(sturmSeqs[0], dcoeffs0, maxSz);
    int num = 0;
    for (int i = 0; i < len; i++)
    {
        int sz = szSeq[i];
        if (sz <= 0)
        {
            break;
        }
        double *row = padded + i * maxSz;
        int pad = maxSz - sz;
        for (int j = 0; j < pad; j++)
        {
            row[j] = 0.0;
        }
        memcpy(row + pad, sturmSeqs[i], sz * sizeof(double));
        num++;
    }
    recurIsolateFast(l, r, fl, fr, lnv, rnv, tol, padded, szSeq, maxSz, num, dcoeffs0, xp, rts);
};

inline void sturmRowNormalizeFused(const double *ROOT_FINDER_RESTRICT u,
                                   const double *ROOT_FINDER_RESTRICT v,
                                   double *ROOT_FINDER_RESTRICT rem,
                                   int orderu, double q0, double q1, double negInvLead)
// Alias-free inner kernel for the common Sturm step where deg(u) == deg(v) + 1.
{
    for (int j = 3; j < orderu; j++)
    {
        rem[j - 2] = (u[j] - q0 * v[j] - q1 * v[j - 1]) * negInvLead;
    }
    rem[orderu - 2] = (u[orderu] - q1 * v[orderu - 1]) * negInvLead;
}

inline int buildSturmSequencePadded(double *ROOT_FINDER_RESTRICT sturmSeqs,
                                    int *ROOT_FINDER_RESTRICT szSeq, int len)
// Build Sturm sequence in-place assuming sturmSeqs[0..len-1] is monic p_0 and
// sturmSeqs[len+1..2*len-1] is monic p_1 (with sturmSeqs[len] == 0.0).
// All rows i = 0..num-1 are right-aligned in [i*len .. (i+1)*len-1] and left-zero-padded.
{
    szSeq[0] = len;
    szSeq[1] = len - 1;

    int num = 2;
    int idx = 0;
    while (szSeq[idx + 1] > 1)
    {
        int lu = szSeq[idx];
        int lv = szSeq[idx + 1];
        double *u = sturmSeqs + (idx + 1) * len - lu;
        double *v = sturmSeqs + (idx + 2) * len - lv;
        double *dstRow = sturmSeqs + (idx + 2) * len;

        int remSz;
        double *rem;

        if (lu == lv + 1)
        {
            int orderu = lu - 1;
            double s = (v[0] < 0.0) ? -1.0 : 1.0;
            double q0 = u[0] * s;
            double q1 = (u[1] - q0 * v[1]) * s;

            if (orderu >= 3)
            {
                double r2 = u[2] - q0 * v[2] - q1 * v[1];
                if (fabs(r2) >= DBL_EPSILON)
                {
                    remSz = lu - 2;
                    int rowIdx = idx + 2;
                    int pad = len - remSz;
                    int batchStart = ((rowIdx & 3) == 0) ? pad : (len - szSeq[rowIdx & ~3]);
                    for (int j = batchStart; j < pad; j++)
                    {
                        dstRow[j] = 0.0;
                    }
                    rem = dstRow + pad;
                    double negInvLead = -1.0 / fabs(r2);
                    rem[0] = (r2 > 0.0) ? -1.0 : 1.0;
                    sturmRowNormalizeFused(u, v, rem, orderu, q0, q1, negInvLead);
                    szSeq[rowIdx] = remSz;
                    num++;
                    idx++;
                    continue;
                }
            }
            else if (orderu == 2)
            {
                double r2 = u[2] - q1 * v[1];
                if (fabs(r2) < DBL_EPSILON)
                {
                    break;
                }
                int rowIdx = idx + 2;
                int pad = len - 1;
                int batchStart = ((rowIdx & 3) == 0) ? pad : (len - szSeq[rowIdx & ~3]);
                for (int j = batchStart; j < pad; j++)
                {
                    dstRow[j] = 0.0;
                }
                dstRow[pad] = (r2 > 0.0) ? -1.0 : 1.0;
                szSeq[rowIdx] = 1;
                num++;
                break;
            }

            // Degree drop inside lu == lv + 1: compute full remainder into right-aligned buffer
            double *r = dstRow + (len - lu);
            for (int j = 2; j < orderu; j++)
            {
                r[j] = u[j] - q0 * v[j] - q1 * v[j - 1];
            }
            r[orderu] = u[orderu] - q1 * v[orderu - 1];

            int k = lv - 2;
            while (k >= 0 && fabs(r[orderu - k]) < DBL_EPSILON)
            {
                r[orderu - k] = 0.0;
                k--;
            }
            remSz = (k <= 0) ? 1 : (k + 1);
            rem = dstRow + (len - remSz);
        }
        else
        {
            double *r = dstRow + (len - lu);
            remSz = polyModGeneral(u, v, r, lu, lv);
            rem = dstRow + (len - remSz);
        }

        double lead = rem[0];
        if (remSz == 1 && fabs(lead) < DBL_EPSILON)
        {
            break;
        }

        int rowIdx = idx + 2;
        int pad = len - remSz;
        int batchStart = ((rowIdx & 3) == 0) ? pad : (len - szSeq[rowIdx & ~3]);
        for (int j = batchStart; j < pad; j++)
        {
            dstRow[j] = 0.0;
        }
        if (remSz > 1)
        {
            double negInvLead = -1.0 / fabs(lead);
            rem[0] = (lead > 0.0) ? -1.0 : 1.0;
            for (int i = 1; i < remSz; i++)
            {
                rem[i] *= negInvLead;
            }
        }
        else
        {
            rem[0] = (lead > 0.0) ? -1.0 : 1.0;
        }

        szSeq[idx + 2] = remSz;
        num++;
        idx++;
        if (remSz == 1)
        {
            break;
        }
    }

    return num;
}

inline std::set<double> isolateRealRootsRaw(const double *coeffs, int len,
                                            double lbound, double ubound, double tol)
{
    std::set<double> rts;
    if (len <= 1)
    {
        return rts;
    }

    int order = len - 1;
    double invLead = 1.0 / coeffs[0];
    double invOrder = 1.0 / (double)order;
    double maxAbs = 0.0;
    int maxQp = -1000000;
    int maxQn = -1000000;

    double sturmSeqs[(RootFinderParam::highestOrder + 1) * (RootFinderParam::highestOrder + 1)];
    double dcoeffs0[RootFinderParam::highestOrder];

    sturmSeqs[0] = 1.0;
    sturmSeqs[len] = 0.0;
    sturmSeqs[len + 1] = 1.0;
    dcoeffs0[0] = (double)order;

    for (int k = 1; k < len; k++)
    {
        double val = coeffs[k] * invLead;
        sturmSeqs[k] = val;
        if (k < order)
        {
            double dc = (double)(order - k) * val;
            dcoeffs0[k] = dc;
            sturmSeqs[len + 1 + k] = dc * invOrder;
        }
        double aval = fabs(val);
        if (aval > maxAbs)
        {
            maxAbs = aval;
        }
        if (aval > 0.0 && std::isfinite(aval))
        {
            bool negPos = (val < 0.0);
            bool negNeg = (k & 1) ? (val > 0.0) : negPos;
            if (negPos || negNeg)
            {
                int numLog = ceilLog2Times4(aval);
                int q = (numLog >= 0) ? (numLog + k - 1) / k : numLog / k;
                if (negPos && q > maxQp)
                {
                    maxQp = q;
                }
                if (negNeg && q > maxQn)
                {
                    maxQn = q;
                }
            }
        }
    }

    // Tight one-sided positive and negative root bounds combining Cauchy's bound
    // with an integer-exponent Fujiwara bound (zero pow() calls, zero divisions).
    double rho_c = 1.0 + maxAbs + 1.0;
    double f0 = sturmSeqs[len - 1];
    bool zeroIsNotRoot = fabs(f0) >= DBL_EPSILON;
    double rho_pos = (maxQp > -999999) ? std::min(rho_c, fujiwaraScaleFromQ(maxQp))
                                       : (zeroIsNotRoot ? 0.0 : 1.0);
    double rho_neg = (maxQn > -999999) ? std::min(rho_c, fujiwaraScaleFromQ(maxQn))
                                       : (zeroIsNotRoot ? 0.0 : 1.0);

    // Tighten the bound to search in
    lbound = std::max(lbound, -rho_neg);
    ubound = std::min(ubound, rho_pos);
    if (lbound >= ubound)
    {
        return rts;
    }

    int szSeq[RootFinderParam::highestOrder + 1];
    int num = buildSturmSequencePadded(sturmSeqs, szSeq, len);

    double xp[RootFinderParam::highestOrder + 1];
    double fl = 0.0, fr = 0.0;
    int lnv = numSignVarZeroPadded(sturmSeqs, szSeq, len, num, lbound, xp, fl);
    int rnv = numSignVarZeroPadded(sturmSeqs, szSeq, len, num, ubound, xp, fr);

    if (lnv <= rnv)
    {
        return rts;
    }

    // Free split at x = 0.0 when 0 lies inside (lbound, ubound) and p(0) != 0:
    // reading the last column avoids a full Sturm evaluation on the first bisection.
    if (lbound < 0.0 && ubound > 0.0 && zeroIsNotRoot && (lnv - rnv) > 1)
    {
        int nv0 = numSignVarAtZero(sturmSeqs, len, num);
        if (lnv != nv0 && rnv != nv0)
        {
            recurIsolateFast(lbound, 0.0, fl, f0, lnv, nv0, tol, sturmSeqs, szSeq, len, num, dcoeffs0, xp, rts);
            recurIsolateFast(0.0, ubound, f0, fr, nv0, rnv, tol, sturmSeqs, szSeq, len, num, dcoeffs0, xp, rts);
            return rts;
        }
        else if (lnv == nv0)
        {
            lbound = 0.0;
            fl = f0;
            lnv = nv0;
        }
        else
        {
            ubound = 0.0;
            fr = f0;
            rnv = nv0;
        }
    }

    recurIsolateFast(lbound, ubound, fl, fr, lnv, rnv, tol, sturmSeqs, szSeq, len, num, dcoeffs0, xp, rts);

    return rts;
}

inline std::set<double> isolateRealRoots(const Eigen::VectorXd &coeffs, double lbound, double ubound, double tol)
// Calculate roots of coeffs(x) inside (lbound, rbound) leveraging Sturm theory
// Requirement: leading coefficient must be nonzero
//              coeffs(lbound) != 0, coeffs(rbound) != 0, lbound < rbound
{
    return isolateRealRootsRaw(coeffs.data(), (int)coeffs.size(), lbound, ubound, tol);
}

} // namespace RootFinderPriv

namespace RootFinder
{

inline Eigen::VectorXd polyConv(const Eigen::VectorXd &lCoef, const Eigen::VectorXd &rCoef)
// Calculate the convolution of lCoef(x) and rCoef(x)
{
    int lSize = (int)lCoef.size();
    int rSize = (int)rCoef.size();
    int outSize = lSize + rSize - 1;
    Eigen::VectorXd result(outSize);
    const double *lp = lCoef.data();
    const double *rp = rCoef.data();
    double *out = result.data();

    for (int i = 0; i < outSize; i++)
    {
        int jStart = i - rSize + 1;
        if (jStart < 0)
        {
            jStart = 0;
        }
        int jEnd = (i < lSize - 1) ? i : (lSize - 1);
        double sum = 0.0;
        for (int j = jStart; j <= jEnd; j++)
        {
            sum += lp[j] * rp[i - j];
        }
        out[i] = sum;
    }

    return result;
}

// // This function needs FFTW 3 and only performs better when the scale is large
// inline Eigen::VectorXd polyConvFFT(const Eigen::VectorXd &lCoef, const Eigen::VectorXd &rCoef)
// // Calculate the convolution of lCoef(x) and rCoef(x) using FFT
// // This function is fast when orders of both poly are larger than 100
// {
//     int paddedLen = lCoef.size() + rCoef.size() - 1;
//     int complexLen = paddedLen / 2 + 1;
//     Eigen::VectorXd result(paddedLen);
//     double *rBuffer = fftw_alloc_real(paddedLen);
//     // Construct FFT plan and buffers
//     fftw_complex *cForwardBuffer = fftw_alloc_complex(complexLen);
//     fftw_complex *cBackwardBuffer = fftw_alloc_complex(complexLen);
//     fftw_plan forwardPlan = fftw_plan_dft_r2c_1d(paddedLen, rBuffer, cForwardBuffer,
//                                                  FFTW_ESTIMATE | FFTW_DESTROY_INPUT);
//     fftw_plan backwardPlan = fftw_plan_dft_c2r_1d(paddedLen, cBackwardBuffer, rBuffer,
//                                                   FFTW_ESTIMATE | FFTW_DESTROY_INPUT);
//     // Pad lCoef by zeros
//     int len = lCoef.size();
//     for (int i = 0; i < len; i++)
//     {
//         rBuffer[i] = lCoef(i);
//     }
//     for (int i = len; i < paddedLen; i++)
//     {
//         rBuffer[i] = 0.0;
//     }
//     // Compute fft(pad(lCoef(x)) and back it up
//     fftw_execute(forwardPlan);
//     memcpy(cBackwardBuffer, cForwardBuffer, sizeof(fftw_complex) * complexLen);
//     // Pad rCoef by zeros
//     len = rCoef.size();
//     for (int i = 0; i < len; i++)
//     {
//         rBuffer[i] = rCoef(i);
//     }
//     for (int i = len; i < paddedLen; i++)
//     {
//         rBuffer[i] = 0.0;
//     }
//     // Compute fft(pad(rCoef(x))
//     fftw_execute(forwardPlan);
//     // Compute fft(pad(lCoef(x)).fft(pad(rCoef(x))
//     double real, imag;
//     for (int i = 0; i < complexLen; i++)
//     {
//         real = cBackwardBuffer[i][0];
//         imag = cBackwardBuffer[i][1];
//         cBackwardBuffer[i][0] = real * cForwardBuffer[i][0] -
//                                 imag * cForwardBuffer[i][1];
//         cBackwardBuffer[i][1] = imag * cForwardBuffer[i][0] +
//                                 real * cForwardBuffer[i][1];
//     }
//     // Compute ifft(fft(pad(lCoef(x)).fft(pad(rCoef(x)))
//     fftw_execute(backwardPlan);
//     // Recover the original intensity
//     double intensity = 1.0 / paddedLen;
//     for (int i = 0; i < paddedLen; i++)
//     {
//         result(i) = rBuffer[i] * intensity;
//     }
//     // Destruct FFT plan and buffers
//     fftw_destroy_plan(forwardPlan);
//     fftw_destroy_plan(backwardPlan);
//     fftw_free(rBuffer);
//     fftw_free(cForwardBuffer);
//     fftw_free(cBackwardBuffer);
//     return result;
// }

inline Eigen::VectorXd polySqr(const Eigen::VectorXd &coef)
// Calculate self-convolution of coef(x)
{
    int coefSize = (int)coef.size();
    int resultSize = coefSize * 2 - 1;
    Eigen::VectorXd result(resultSize);
    const double *cp = coef.data();
    double *out = result.data();

    for (int i = 0; i < resultSize; i++)
    {
        double temp = 0.0;
        int lbound = i - coefSize + 1;
        lbound = lbound > 0 ? lbound : 0;
        int rbound = coefSize < (i + 1) ? coefSize : (i + 1);
        rbound += lbound;
        if (rbound & 1) // faster than rbound % 2 == 1
        {
            rbound >>= 1; // faster than rbound /= 2
            temp = cp[rbound] * cp[rbound];
        }
        else
        {
            rbound >>= 1; // faster than rbound /= 2
        }

        double cross = 0.0;
        for (int j = lbound; j < rbound; j++)
        {
            cross += cp[j] * cp[i - j];
        }
        out[i] = temp + 2.0 * cross;
    }

    return result;
}

inline double polyVal(const Eigen::VectorXd &coeffs, double x,
                      bool numericalStability = true)
// Evaluate the polynomial at x, i.e., coeffs(x)
// Horner scheme is faster yet less stable
// Stable one should be used when coeffs(x) is close to 0.0
{
    int len = (int)coeffs.size();
    if (len <= 0)
    {
        return 0.0;
    }

    const double *p = coeffs.data();
    if (numericalStability)
    {
        return RootFinderPriv::polyEval(p, len, x);
    }

    if (fabs(x) < DBL_EPSILON)
    {
        return p[len - 1];
    }
    if (x == 1.0)
    {
        return coeffs.sum();
    }

    double retVal = 0.0;
    for (int i = 0; i < len; i++)
    {
        retVal = retVal * x + p[i];
    }
    return retVal;
}

inline int countRoots(const Eigen::VectorXd &coeffs, double l, double r)
// Count the number of distinct roots of coeffs(x) inside (l, r), leveraging Sturm theory
// Boundary values, i.e., coeffs(l) and coeffs(r), must be nonzero
{
    int nRoots = 0;

    int originalSize = (int)coeffs.size();
    const double *data = coeffs.data();
    int valid = originalSize;
    for (int i = 0; i < originalSize; i++)
    {
        if (fabs(data[i]) < DBL_EPSILON)
        {
            valid--;
        }
        else
        {
            break;
        }
    }

    if (valid > 1 && fabs(data[originalSize - 1]) > DBL_EPSILON)
    {
        const double *start = data + (originalSize - valid);
        int order = valid - 1;
        double invLead = 1.0 / start[0];
        double invOrder = 1.0 / (double)order;

        double sturmSeqs[(RootFinderParam::highestOrder + 1) * (RootFinderParam::highestOrder + 1)];
        int szSeq[RootFinderParam::highestOrder + 1];

        sturmSeqs[0] = 1.0;
        sturmSeqs[valid] = 0.0;
        sturmSeqs[valid + 1] = 1.0;
        for (int i = 1; i < valid; i++)
        {
            double val = start[i] * invLead;
            sturmSeqs[i] = val;
            if (i < order)
            {
                sturmSeqs[valid + 1 + i] = (double)(order - i) * val * invOrder;
            }
        }

        int num = RootFinderPriv::buildSturmSequencePadded(sturmSeqs, szSeq, valid);

        double xpl[RootFinderParam::highestOrder + 1];
        double xpr[RootFinderParam::highestOrder + 1];
        nRoots = RootFinderPriv::countSignVarDiffTwoPoints(sturmSeqs, szSeq, valid, num, l, r, xpl, xpr);
    }

    return nRoots;
}

inline std::set<double> solvePolynomial(const Eigen::VectorXd &coeffs, double lbound, double ubound, double tol, bool isolation = true)
// Calculate roots of coeffs(x) inside (lbound, rbound)
//
// Closed-form solutions are employed for reduced_order < 5
// isolation = true:
//                    Sturm' theory and some geometrical property are employed to bracket each root
//                    Safe-Newton is employed to shrink the interval efficiently
// isolation = false:
//                    Eigen values of polynomial companion matrix are calculated
//
// Requirement: leading coefficient must be nonzero
//              coeffs(lbound) != 0, coeffs(rbound) != 0, lbound < rbound
{
    std::set<double> rts;

    int totalSize = (int)coeffs.size();
    const double *data = coeffs.data();
    int valid = totalSize;
    for (int i = 0; i < totalSize; i++)
    {
        if (fabs(data[i]) < DBL_EPSILON)
        {
            valid--;
        }
        else
        {
            break;
        }
    }

    int offset = 0;
    int nonzeros = valid;
    if (valid > 0)
    {
        for (int i = 0; i < valid; i++)
        {
            if (fabs(data[totalSize - i - 1]) < DBL_EPSILON)
            {
                nonzeros--;
                offset++;
            }
            else
            {
                break;
            }
        }
    }

    if (nonzeros == 0)
    {
        if (INFINITY > lbound && INFINITY < ubound)
        {
            rts.insert(INFINITY);
        }
        if (-INFINITY > lbound && -INFINITY < ubound)
        {
            rts.insert(-INFINITY);
        }
    }
    else if (nonzeros == 1 && offset == 0)
    {
        return rts;
    }
    else
    {
        const double *start = data + (totalSize - valid);

        if (nonzeros <= 5)
        {
            double c5[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
            for (int i = 0; i < nonzeros; i++)
            {
                c5[5 - nonzeros + i] = start[i];
            }
            double out[4];
            int count = RootFinderPriv::solveQuartArray(c5[0], c5[1], c5[2], c5[3], c5[4], out);
            for (int i = 0; i < count; i++)
            {
                if (out[i] > lbound && out[i] < ubound)
                {
                    rts.insert(out[i]);
                }
            }
            if (offset > 0 && 0.0 > lbound && 0.0 < ubound)
            {
                rts.insert(0.0);
            }
            return rts;
        }
        else if (isolation)
        {
            rts = RootFinderPriv::isolateRealRootsRaw(start, nonzeros, lbound, ubound, tol);
            if (offset > 0 && 0.0 > lbound && 0.0 < ubound)
            {
                rts.insert(0.0);
            }
            for (auto it = rts.begin(); it != rts.end();)
            {
                if (*it > lbound && *it < ubound)
                {
                    it++;
                }
                else
                {
                    it = rts.erase(it);
                }
            }
            return rts;
        }
        else
        {
            Eigen::VectorXd ncoeffs(nonzeros);
            memcpy(ncoeffs.data(), start, nonzeros * sizeof(double));
            rts = RootFinderPriv::eigenSolveRealRoots(ncoeffs, lbound, ubound, tol);
            if (offset > 0 && 0.0 > lbound && 0.0 < ubound)
            {
                rts.insert(0.0);
            }
            for (auto it = rts.begin(); it != rts.end();)
            {
                if (*it > lbound && *it < ubound)
                {
                    it++;
                }
                else
                {
                    it = rts.erase(it);
                }
            }
            return rts;
        }
    }

    return rts;
}

} // namespace RootFinder

#undef ROOT_FINDER_RESTRICT

#endif

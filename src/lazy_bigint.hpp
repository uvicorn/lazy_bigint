// Lazy BigInt library (header-only) for C++23
// Supports lazy addition, subtraction, multiplication (FFT), division

#ifndef LAZY_BIGINT_HPP
#define LAZY_BIGINT_HPP

#include <algorithm>
#include <compare>
#include <cmath>
#include <complex>
#include <concepts>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace lazy_bigint {

class BigInt {
public:
    // base = 1000 (3 decimal digits per limb)
    static constexpr int BASE = 1000;
    static constexpr int BASE_DIGS = 3;

    std::vector<int> a; // little-endian limbs
    int sign = 1;

    BigInt() = default;
    BigInt(long long v) { *this = v; }
    BigInt(const std::string &s) { read(s); }

    BigInt &operator=(long long v) {
        sign = 1;
        if (v < 0) sign = -1, v = -v;
        a.clear();
        while (v) {
            a.push_back(v % BASE);
            v /= BASE;
        }
        return *this;
    }

    bool isZero() const { return a.empty(); }

    std::string toString() const {
        if (isZero()) return "0";
        std::ostringstream oss;
        if (sign == -1) oss << '-';
        int n = a.size();
        oss << a.back();
        for (int i = n - 2; i >= 0; --i) {
            oss << std::setw(BASE_DIGS) << std::setfill('0') << a[i];
        }
        return oss.str();
    }

    void trim() {
        while (!a.empty() && a.back() == 0) a.pop_back();
        if (a.empty()) sign = 1;
    }

    void read(const std::string &s) {
        sign = 1; a.clear();
        int pos = 0; while (pos < (int)s.size() && isspace((unsigned char)s[pos])) ++pos;
        if (pos < (int)s.size() && (s[pos] == '-' || s[pos] == '+')) { if (s[pos] == '-') sign = -1; ++pos; }
        while (pos < (int)s.size() && s[pos] == '0') ++pos;
        for (int i = s.size() - 1; i >= pos; i -= BASE_DIGS) {
            int x = 0;
            int l = std::max(pos, i - BASE_DIGS + 1);
            for (int j = l; j <= i; ++j) x = x * 10 + (s[j] - '0');
            a.push_back(x);
        }
        trim();
    }

    // Compare absolute values
    static int cmpAbs(const BigInt &x, const BigInt &y) {
        if (x.a.size() != y.a.size()) return x.a.size() < y.a.size() ? -1 : 1;
        for (int i = (int)x.a.size() - 1; i >= 0; --i) if (x.a[i] != y.a[i]) return x.a[i] < y.a[i] ? -1 : 1;
        return 0;
    }

    static BigInt addAbs(const BigInt &x, const BigInt &y) {
        BigInt res;
        int carry = 0;
        size_t n = std::max(x.a.size(), y.a.size());
        res.a.resize(n);
        for (size_t i = 0; i < n; ++i) {
            int s = carry;
            if (i < x.a.size()) s += x.a[i];
            if (i < y.a.size()) s += y.a[i];
            carry = s >= BASE;
            if (carry) s -= BASE;
            res.a[i] = s;
        }
        if (carry) res.a.push_back(carry);
        return res;
    }

    static BigInt subAbs(const BigInt &x, const BigInt &y) {
        // assume |x| >= |y|
        BigInt res;
        int carry = 0;
        res.a.resize(x.a.size());
        for (size_t i = 0; i < x.a.size(); ++i) {
            int s = x.a[i] - carry - (i < y.a.size() ? y.a[i] : 0);
            carry = 0;
            if (s < 0) s += BASE, carry = 1;
            res.a[i] = s;
        }
        res.trim();
        return res;
    }

    // multiply by small int
    BigInt mulInt(int m) const {
        if (m == 0 || isZero()) return BigInt(0);
        BigInt res;
        res.sign = sign * (m < 0 ? -1 : 1);
        long long carry = 0;
        int mm = std::abs(m);
        res.a.resize(a.size());
        for (size_t i = 0; i < a.size(); ++i) {
            long long cur = carry + 1ll * a[i] * mm;
            res.a[i] = int(cur % BASE);
            carry = cur / BASE;
        }
        while (carry) { res.a.push_back(int(carry % BASE)); carry /= BASE; }
        res.trim();
        return res;
    }

    // comparison operators
    bool operator<(const BigInt &v) const {
        if (sign != v.sign) return sign < v.sign;
        int cmp = cmpAbs(*this, v);
        return sign == 1 ? (cmp < 0) : (cmp > 0);
    }

    bool operator==(const BigInt &v) const { return sign == v.sign && a == v.a; }

    // naive add/sub, used by evaluation
    static BigInt add(const BigInt &x, const BigInt &y) {
        if (x.sign == y.sign) {
            BigInt r = addAbs(x, y); r.sign = x.sign; return r;
        }
        if (cmpAbs(x, y) >= 0) { BigInt r = subAbs(x, y); r.sign = x.sign; return r; }
        BigInt r = subAbs(y, x); r.sign = y.sign; return r;
    }

    static BigInt sub(const BigInt &x, const BigInt &y) {
        if (x.sign != y.sign) {
            BigInt r = addAbs(x, y); r.sign = x.sign; return r;
        }
        if (cmpAbs(x, y) >= 0) { BigInt r = subAbs(x, y); r.sign = x.sign; return r; }
        BigInt r = subAbs(y, x); r.sign = -x.sign; return r;
    }

    // FFT multiply (improved precision using long double)
    static BigInt mulFFT(const BigInt &x, const BigInt &y) {
        if (x.isZero() || y.isZero()) return BigInt(0);
        using lcomplex = std::complex<long double>;
        const long double PI = acosl(-1.0L);
        std::vector<lcomplex> fa(x.a.begin(), x.a.end()), fb(y.a.begin(), y.a.end());
        size_t n = 1; while (n < x.a.size() + y.a.size()) n <<= 1;
        fa.resize(n); fb.resize(n);

        auto fft = [&](auto &self, std::vector<lcomplex> &f, bool invert) -> void {
            size_t n = f.size();
            for (size_t i = 1, j = 0; i < n; ++i) {
                size_t bit = n >> 1;
                for (; j & bit; bit >>= 1) j ^= bit;
                j ^= bit;
                if (i < j) std::swap(f[i], f[j]);
            }
            for (size_t len = 2; len <= n; len <<= 1) {
                long double ang = 2 * PI / (long double)len * (invert ? -1 : 1);
                lcomplex wlen(cosl(ang), sinl(ang));
                for (size_t i = 0; i < n; i += len) {
                    lcomplex w(1);
                    for (size_t j = 0; j < len/2; ++j) {
                        lcomplex u = f[i+j];
                        lcomplex v = f[i+j+len/2] * w;
                        f[i+j] = u + v;
                        f[i+j+len/2] = u - v;
                        w *= wlen;
                    }
                }
            }
            if (invert) for (size_t i = 0; i < n; ++i) f[i] /= (long double)n;
        };

        fft(fft, fa, false); fft(fft, fb, false);
        for (size_t i = 0; i < n; ++i) fa[i] *= fb[i];
        fft(fft, fa, true);

        BigInt res;
        res.sign = x.sign * y.sign;
        res.a.resize(n);
        long long carry = 0;
        for (size_t i = 0; i < n; ++i) {
            long long t = (long long)std::llround(fa[i].real()) + carry;
            res.a[i] = int(t % BASE);
            carry = t / BASE;
        }
        while (carry) { res.a.push_back(int(carry % BASE)); carry /= BASE; }
        res.trim();
        return res;
    }

    // division using digit-by-digit with binary search per quotient digit
    static std::pair<BigInt, BigInt> divmod(const BigInt &aa, const BigInt &bb) {
        if (bb.isZero()) throw std::runtime_error("Division by zero");
        BigInt a = aa; BigInt b = bb;
        a.sign = b.sign = 1;
        if (cmpAbs(a,b) < 0) return {BigInt(0), aa};
        int n = a.a.size();
        BigInt q; q.a.assign(n, 0);
        BigInt cur;
        for (int i = n - 1; i >= 0; --i) {
            // shift cur by base and add a.a[i]
            if (!cur.a.empty()) cur.a.insert(cur.a.begin(), 0);
            if (cur.a.empty()) cur.a.push_back(a.a[i]); else cur.a[0] = a.a[i];
            cur.trim();
            // find maximal x in [0, BASE-1] such that b * x <= cur
            int lo = 0, hi = BASE - 1, ans = 0;
            while (lo <= hi) {
                int mid = (lo + hi) >> 1;
                BigInt prod = b.mulInt(mid);
                if (!(cur < prod)) { ans = mid; lo = mid + 1; }
                else hi = mid - 1;
            }
            q.a[i] = ans;
            if (ans) cur = sub(cur, b.mulInt(ans));
        }
        q.sign = aa.sign * bb.sign;
        q.trim();
        cur.sign = aa.sign;
        cur.trim();
        return {q, cur};
    }
};



// Expression templates for lazy evaluation
template <typename T> struct Expr { const T &self() const { return static_cast<const T&>(*this); } BigInt eval() const { return self().eval(); } };

struct Val : Expr<Val> { BigInt v; Val() = default; Val(const BigInt &x): v(x) {} BigInt eval() const { return v; } };

template <typename L, typename R, typename Op>
struct BinExpr : Expr<BinExpr<L,R,Op>> {
    L l; R r; BinExpr(const L &l_, const R &r_) : l(l_), r(r_) {}
    BigInt eval() const { return Op::apply(l.eval(), r.eval()); }
};

// Helpers to wrap values into expressions
template <typename T>
auto wrap(const T &x) -> std::conditional_t<std::is_base_of_v<Expr<T>, T>, T, Val> {
    if constexpr (std::is_base_of_v<Expr<T>, T>) return x; else return Val(x);
}

// Operation structs
struct OpAdd { static BigInt apply(const BigInt &a, const BigInt &b) { return BigInt::add(a,b); } };
struct OpSub { static BigInt apply(const BigInt &a, const BigInt &b) { return BigInt::sub(a,b); } };
struct OpMul { static BigInt apply(const BigInt &a, const BigInt &b) { return BigInt::mulFFT(a,b); } };
struct OpDiv { static BigInt apply(const BigInt &a, const BigInt &b) { return BigInt::divmod(a,b).first; } };

// operator overloads for expressions and BigInt
template <typename L, typename R>
auto operator+(const L &l, const R &r) {
    return BinExpr<decltype(wrap(l)), decltype(wrap(r)), OpAdd>(wrap(l), wrap(r));
}
template <typename L, typename R>
auto operator-(const L &l, const R &r) {
    return BinExpr<decltype(wrap(l)), decltype(wrap(r)), OpSub>(wrap(l), wrap(r));
}
template <typename L, typename R>
auto operator*(const L &l, const R &r) {
    return BinExpr<decltype(wrap(l)), decltype(wrap(r)), OpMul>(wrap(l), wrap(r));
}
template <typename L, typename R>
auto operator/(const L &l, const R &r) {
    return BinExpr<decltype(wrap(l)), decltype(wrap(r)), OpDiv>(wrap(l), wrap(r));
}

// Allow direct evaluation from BigInt or expressions
inline BigInt eval(const BigInt &x) { return x; }
template <typename E>
inline BigInt eval(const Expr<E> &e) { return e.eval(); }

// --- Lazy comparisons ---
// detect types that have eval()
// Concept: type providing eval() -> BigInt
template <typename T>
concept HasEval = requires(const T &t) { { t.eval() } -> std::same_as<BigInt>; };

// Helper alias to represent wrapped expression types
template <typename T>
using WrapT = decltype(wrap(std::declval<T>()));

template <typename L, typename R>
struct LazyEq {
    WrapT<L> l;
    WrapT<R> r;
    LazyEq(WrapT<L> l_, WrapT<R> r_) : l(l_), r(r_) {}
    explicit operator bool() const { return l.eval() == r.eval(); }
};

// operator== lazy when at least one operand is expression-like
template <typename L, typename R>
requires (HasEval<L> || HasEval<R>)
auto operator==(const L &l, const R &r) {
    return LazyEq<L,R>(wrap(l), wrap(r));
}

// Lazy three-way comparison convertible to std::strong_ordering
template <typename L, typename R>
struct LazyOrdering {
    WrapT<L> l;
    WrapT<R> r;
    LazyOrdering(WrapT<L> l_, WrapT<R> r_) : l(l_), r(r_) {}
    explicit operator std::strong_ordering() const {
        lazy_bigint::BigInt aval = l.eval();
        lazy_bigint::BigInt bval = r.eval();
        if (aval == bval) return std::strong_ordering::equal;
        return (aval < bval) ? std::strong_ordering::less : std::strong_ordering::greater;
    }
};

// full operator<=> that returns LazyOrdering and evaluates only on conversion
template <typename L, typename R>
requires (HasEval<L> || HasEval<R>)
auto operator<=>(const L &l, const R &r) {
    return LazyOrdering<L,R>(wrap(l), wrap(r));
}

// modulo operator using divmod
struct OpMod { static BigInt apply(const BigInt &a, const BigInt &b) { return BigInt::divmod(a,b).second; } };

template <typename L, typename R>
auto operator%(const L &l, const R &r) {
    return BinExpr<decltype(wrap(l)), decltype(wrap(r)), OpMod>(wrap(l), wrap(r));
}

// gcd utility (evaluated eagerly on BigInt arguments or expressions via eval)
inline BigInt gcd(BigInt a, BigInt b) {
    a.sign = b.sign = 1;
    while (!b.isZero()) {
        BigInt r = BigInt::divmod(a,b).second;
        a = b;
        b = r;
    }
    return a;
}

// stream output
inline std::ostream &operator<<(std::ostream &os, const BigInt &v) {
    os << v.toString();
    return os;
}

} // namespace lazy_bigint

#endif // LAZY_BIGINT_HPP

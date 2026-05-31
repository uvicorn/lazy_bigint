#include <gtest/gtest.h>
#include "../src/lazy_bigint.hpp"

using namespace lazy_bigint;

#include <random>

// naive decimal multiplication for verification
static std::string naive_mul(const std::string &a, const std::string &b) {
    if (a == "0" || b == "0") return "0";
    int n = a.size(), m = b.size();
    std::vector<int> res(n + m);
    for (int i = n - 1; i >= 0; --i) {
        for (int j = m - 1; j >= 0; --j) {
            int ai = a[i] - '0';
            int bj = b[j] - '0';
            res[i + j + 1] += ai * bj;
        }
    }
    for (int i = (int)res.size() - 1; i > 0; --i) {
        if (res[i] >= 10) {
            res[i - 1] += res[i] / 10;
            res[i] %= 10;
        }
    }
    size_t p = 0; while (p < res.size() && res[p] == 0) ++p;
    std::string s;
    for (; p < res.size(); ++p) s.push_back(char('0' + res[p]));
    return s.empty() ? std::string("0") : s;
}

static std::string rand_dec(std::mt19937 &rng, int len) {
    std::uniform_int_distribution<int> d9(0, 9), d1(1, 9);
    std::string s;
    s.reserve(len);
    s.push_back(char('0' + d1(rng)));
    for (int i = 1; i < len; ++i) s.push_back(char('0' + d9(rng)));
    return s;
}

TEST(BigIntConstruct, ToString) {
    EXPECT_EQ(BigInt("0").toString(), "0");
    EXPECT_EQ(BigInt("00123").toString(), "123");
    EXPECT_EQ(BigInt("-2500").toString(), "-2500");
}

TEST(BigIntArith, AddSub) {
    EXPECT_EQ(BigInt::add(BigInt("123"), BigInt("77")).toString(), "200");
    EXPECT_EQ(BigInt::sub(BigInt("200"), BigInt("77")).toString(), "123");
    EXPECT_EQ(BigInt::add(BigInt("-5"), BigInt("3")).toString(), "-2");
    EXPECT_EQ(BigInt::sub(BigInt("-5"), BigInt("3")).toString(), "-8");
}

TEST(BigIntArith, MulFFT) {
    EXPECT_EQ(BigInt::mulFFT(BigInt("1234"), BigInt("5678")).toString(), "7006652");
    EXPECT_EQ(BigInt::mulFFT(BigInt("0"), BigInt("12345")).toString(), "0");
    EXPECT_EQ(BigInt::mulFFT(BigInt("-12"), BigInt("34")).toString(), "-408");
}

TEST(BigIntArith, Divmod) {
    auto [q1, r1] = BigInt::divmod(BigInt("100"), BigInt("30"));
    EXPECT_EQ(q1.toString(), "3");
    EXPECT_EQ(r1.toString(), "10");

    auto [q2, r2] = BigInt::divmod(BigInt("5"), BigInt("10"));
    EXPECT_EQ(q2.toString(), "0");
    EXPECT_EQ(r2.toString(), "5");
}

TEST(BigIntLazy, Expressions) {
    BigInt a("123456789");
    BigInt b("987654321");
    auto expr = (a + b) * (a - b);
    EXPECT_EQ(eval(expr).toString(), "-960219479039780520");
    EXPECT_EQ(eval(BigInt("100") / BigInt("25")).toString(), "4");
}

TEST(BigIntModGcd, ModAndGcd) {
    BigInt a("12345678901234567890");
    BigInt b("9876543210987654321");
    EXPECT_EQ(eval(a % b).toString(), "2469135690246913569");

    BigInt x("81"), y("153");
    BigInt g = gcd(x, y);
    EXPECT_EQ(g.toString(), "9");
    EXPECT_EQ(BigInt::divmod(x, g).second.toString(), "0");
    EXPECT_EQ(BigInt::divmod(y, g).second.toString(), "0");
}

TEST(BigIntEdge, NegativeAndZero) {
    EXPECT_EQ(eval(BigInt("-12") * BigInt("-3")).toString(), "36");
    EXPECT_EQ(eval(BigInt("-12") + BigInt("3")).toString(), "-9");
    EXPECT_EQ(eval(BigInt("0") + BigInt("0")).toString(), "0");
    EXPECT_EQ(eval(BigInt("0") * BigInt("123456")).toString(), "0");
}

TEST(BigIntLazyChecks, LazyEqualityAndThreeWay) {
    bool calledEq = false;
    bool calledThree = false;

    struct Track : Expr<Track> {
        mutable bool *flag;
        BigInt value;
        Track(bool *f, BigInt v) : flag(f), value(v) {}
        BigInt eval() const { *flag = true; return value; }
    };

    Track t1(&calledEq, BigInt("100"));
    BigInt b("100");

    // equality should be lazy
    auto leq = (t1 == b);
    EXPECT_FALSE(calledEq);
    bool eqres = static_cast<bool>(leq);
    EXPECT_TRUE(calledEq);
    EXPECT_TRUE(eqres);

    // three-way should be lazy and convertible to strong_ordering
    Track t2(&calledThree, BigInt("50"));
    auto lthree = (t2 <=> b);
    EXPECT_FALSE(calledThree);
    std::strong_ordering ord = static_cast<std::strong_ordering>(lthree);
    EXPECT_TRUE(calledThree);
    EXPECT_EQ(ord, std::strong_ordering::less);
}

TEST(BigIntEdge, ZeroAndNormalization) {
    EXPECT_EQ(BigInt("-0").toString(), "0");
    EXPECT_EQ(BigInt("000").toString(), "0");
}

TEST(BigIntDiv, DivisionByZero) {
    EXPECT_THROW(BigInt::divmod(BigInt("1"), BigInt("0")), std::runtime_error);
}

TEST(BigIntGcd, WithZero) {
    EXPECT_EQ(gcd(BigInt("0"), BigInt("12345")).toString(), "12345");
    EXPECT_EQ(gcd(BigInt("12345"), BigInt("0")).toString(), "12345");
}

TEST(BigIntStress, RandomMulDivInvariants) {
    std::mt19937 rng(123456);
    for (int t = 0; t < 30; ++t) {
        int la = 1 + (rng() % 80);
        int lb = 1 + (rng() % 80);
        std::string sa = rand_dec(rng, la);
        std::string sb = rand_dec(rng, lb);
        BigInt A(sa), B(sb);
        // verify multiply equals naive decimal multiply
        std::string prod_expected = naive_mul(sa, sb);
        BigInt prod = BigInt::mulFFT(A, B);
        EXPECT_EQ(prod.toString(), prod_expected);

        // verify divmod: A = B * q + r, and 0 <= r < B
        if (sb != "0") {
            auto pr = BigInt::divmod(A, B);
            BigInt recomb = BigInt::add(BigInt::mulFFT(pr.first, B), pr.second);
            EXPECT_EQ(recomb.toString(), A.toString());
            // remainder < B (compare abs)
            EXPECT_TRUE(BigInt::cmpAbs(pr.second, B) < 0 || pr.second.isZero());
        }
    }
}

int main(int argc, char **argv) {
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}


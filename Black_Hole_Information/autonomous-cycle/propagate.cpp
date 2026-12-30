// Fixed-point Taylor recurrence. Only exact integers, including all divisions.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>

using Int = std::int64_t;
using Wide = __int128_t;
constexpr int n=1024, steps=1024, degree=28;
constexpr Int D=10000000000000000LL;
using Vec=std::array<Int,n+1>;

Int trunc_step(Wide x, int k) {
    const Wide y=x/(Wide(k)*D);
    assert(-6*D < y && y < 6*D);
    return static_cast<Int>(y);
}

int main() {
    std::array<Int,n+2> edges{};
    Int unit;
    Vec zone{};
    std::cin >> unit;
    assert(0<unit && unit<D);
    for (int j=1;j<=n;++j) {
        std::cin >> edges[j];
        assert(0<edges[j] && edges[j]<D);
    }
    for (Int &a : zone) {
        std::cin >> a;
        assert(0<=a && a<=4);
    }
    assert(std::cin);
    for (int c=0;c<2;++c) for (int b=0;b<2;++b) {
        Vec re{},im{},diag{};
        re[0]=D;
        for (int j=0;j<=n;++j) {
            diag[j]=unit*(zone[j]==2 ? b : ((zone[j]==0 || zone[j]==4) ? c : 0));
        }
        for (int step=0;step<steps;++step) {
            Vec a=re,d=im,v{},w{};
            for (int k=1;k<=degree;++k) {
                for (int j=0;j<=n;++j) {
                    const auto apply=[&](const Vec &x)->Wide {
                        return Wide(diag[j])*x[j]+(j>0?Wide(edges[j])*x[j-1]:0)
                          +(j<n?Wide(edges[j+1])*x[j+1]:0);
                    };
                    v[j]=trunc_step(-apply(d),k);
                    w[j]=trunc_step(apply(a),k);
                    re[j]+=v[j];
                    im[j]+=w[j];
                    assert(-32*D<re[j] && re[j]<32*D && -32*D<im[j] && im[j]<32*D);
                }
                a.swap(v);
                d.swap(w);
            }
        }
        for (int j=0;j<=n;++j) std::cout << re[j] << ' ' << im[j] << '\n';
    }
}

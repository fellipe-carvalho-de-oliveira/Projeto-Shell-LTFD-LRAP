// Experimental reference only: do not replace the original solver implicitly.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

extern "C" void candidate_gelss(int m, int n, double* a, double* b,
                                double* s, double rcond, int* rank, int* info);
using Vec = std::vector<double>;
using Mat = std::vector<Vec>;
struct Result { Vec x, s; int rank; };

Result solve(const Mat& a, const Vec& b) {
    if (a.empty() || a.front().empty() || a.size() != b.size() ||
        a.size() > std::numeric_limits<int>::max() ||
        a.front().size() > std::numeric_limits<int>::max())
        throw std::invalid_argument("invalid dimensions");
    const int m = static_cast<int>(a.size()), n = static_cast<int>(a.front().size());
    Vec ac(static_cast<size_t>(m)*n), bc(std::max(m,n)), s(std::min(m,n));
    for (int i=0;i<m;++i) {
        if (a[i].size()!=static_cast<size_t>(n) || !std::isfinite(b[i]))
            throw std::invalid_argument("invalid row or RHS");
        bc[i]=b[i];
        for(int j=0;j<n;++j) {
            if (!std::isfinite(a[i][j])) throw std::invalid_argument("nonfinite matrix");
            ac[static_cast<size_t>(j)*m+i]=a[i][j];
        }
    }
    // Relative cutoff, a proposed policy for this experiment only.
    double rcond = std::numeric_limits<double>::epsilon()*std::max(m,n);
    int rank=0, info=0;
    candidate_gelss(m,n,ac.data(),bc.data(),s.data(),rcond,&rank,&info);
    if(info || rank<0 || rank>std::min(m,n)) throw std::runtime_error("DGELSS failure");
    bc.resize(n);
    for (double v:bc) if (!std::isfinite(v)) throw std::runtime_error("nonfinite solution");
    for (double v:s) if (!std::isfinite(v) || v<0) throw std::runtime_error("invalid singular value");
    return {bc,s,rank};
}

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}
void close(const Vec& x,const Vec& expected,double tol=1e-10) {
    require(x.size()==expected.size(),"size mismatch");
    for(size_t i=0;i<x.size();++i)
        require(std::abs(x[i]-expected[i])<=tol*std::max(1.0,std::abs(expected[i])),"solution mismatch");
}
double norm(const Vec& x) { double n=0; for(double v:x) n=std::hypot(n,v); return n; }
Vec mul(const Mat& a,const Vec& x) {
    Vec b(a.size());
    for(size_t i=0;i<a.size();++i) for(size_t j=0;j<x.size();++j) b[i]+=a[i][j]*x[j];
    return b;
}
int main() {
    try {
        auto verify=[](const Mat& a,const Vec& b,const Vec& expected,int rank) {
            auto r=solve(a,b); require(r.rank==rank,"rank mismatch"); close(r.x,expected);
        };
        verify({{3,2,-1},{2,-2,4},{-1,.5,-1}},{-1,6,-2},{1,-2,0},3);
        verify({{1,1}},{2},{1,1},1);
        verify({{1,1},{2,2}},{2,4},{1,1},1);
        verify({{1,1},{1,1}},{2,4},{1.5,1.5},1);
        verify({{1},{1},{1}},{1,2,3},{2},1);
        verify({{0,0},{0,0}},{1,2},{0,0},0);
        verify({{1,0},{0,1e-10}},{1,1e-10},{1,1},2);
        verify({{1e-8,1e-8}},{2e-8},{1,1},1);
        // Matrix copied from Actions 46955253660, species in printed order.
        Mat a={{-1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,-1,0,-1,1,0,0,0,0,0,0,0,0,0,0,0},
            {1,-2,0,-1,0,1,0,0,0,0,0,0,0,0,0,0},
            {0,-1,0,0,0,0,-1,1,0,0,0,0,0,0,0,0},
            {-1,1,0,0,0,0,0,0,-1,1,0,0,0,0,0,0},
            {0,0,0,-1,0,0,0,0,-1,0,1,0,0,0,0,0},
            {0,1,0,0,0,0,0,0,0,0,0,-1,1,0,0,0},
            {0,2,0,0,0,0,0,0,0,0,0,-1,0,1,0,0},
            {0,0,0,1,0,0,0,0,0,0,0,0,0,0,-1,1}};
        Vec b={-13.9948,10.3393,16.6807,1.97894,-11.809,2.9281,-9.83136,-22.9987,-8.50143};
        for(double& v:b) v*=-8.314462618*298.15; // retain legacy interpretation of lnK
        auto r=solve(a,b); require(r.rank==9,"stoichiometric rank mismatch");
        auto ax=mul(a,r.x); close(ax,b);
        require(std::abs(norm(r.x)-31787.6943652)<1e-5,"minimum norm mismatch");
        std::cout<<std::setprecision(16)<<"rank="<<r.rank<<" norm="<<norm(r.x)<<'\n';
        for(size_t i=0;i<b.size();++i) ax[i]-=b[i];
        std::cout<<"residual norm="<<norm(ax)<<"\nsingular values:";
        for(double v:r.s) std::cout<<' '<<v;
        std::cout<<"\n8 synthetic tests and stoichiometric case passed\n";
        // Leal, Kulik and Saar (2016), DOI 10.1016/j.chemgeo.2016.05.029:
        // Table 2 contains decimal log K; Table 1 reports apparent mu in kJ/mol.
        // The original lnK experiment above remains unchanged for comparison.
        for (double& v:b) v*=std::log(10.0);
        const auto physical=solve(a,b);
        require(physical.rank==9,"published case rank mismatch");
        close(mul(a,physical.x),b);
        const Vec published={-15.997,40.731,23.154,13.201,-5.084,15.447,
            -14.718,14.718,-2.388,8.289,-5.901,-21.734,-6.347,28.081,-17.663,17.663};
        double max_difference=0;
        for(size_t i=0;i<published.size();++i) {
            const double delta=std::abs(physical.x[i]-1000.0*published[i]);
            max_difference=std::max(max_difference,delta);
            // Half of the last published decimal in kJ/mol, not a legacy tolerance.
            require(delta<=0.5,"published apparent potential outside rounding interval");
        }
        auto reconstructed=mul(a,physical.x);
        double max_log10_error=0;
        for(size_t i=0;i<b.size();++i)
            max_log10_error=std::max(max_log10_error,
                std::abs(reconstructed[i]-b[i])/(8.314462618*298.15*std::log(10.0)));
        std::cout<<"Published Table 1: 16/16 apparent potentials within rounding interval; max error J/mol="
                 <<max_difference<<" norm J/mol="<<norm(physical.x)
                 <<" max reconstructed log10K error="<<max_log10_error<<'\n';
    } catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
}

// Finite-time law from the recursive tree action. k bits suffice if 2^k > horizon+1.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <vector>

int action(int letter, int word, int bits) {
    if (!bits) return 0;
    if (!letter) return word ^ 1;  // a swaps the first bit.
    const int head=word&1;
    if (!head && letter==3) return word;
    const int section=!head ? 0 : (letter==3 ? 1 : letter+1);
    return head | (action(section,word>>1,bits-1)<<1);
}

int main(int argc, char **argv) {
    if (argc!=3) return 2;
    const int horizon=std::atoi(argv[1]);
    const double rho=std::atof(argv[2]);
    if (horizon<1 || horizon>1000 || rho<=0 || rho>1) return 2;
    int bits=1;
    while ((1<<bits)<=horizon+1) ++bits;
    const int size=1<<bits, width=horizon+1;
    std::vector<int> words{size-1}, rank(size,-1);
    rank[size-1]=0;
    for (size_t j=0; j<words.size(); ++j) {
        for (int s=0; s<4; ++s) {
            const int y=action(s,words[j],bits);
            if (rank[y]<0) {
                rank[y]=words.size();
                words.push_back(y);
            }
        }
    }
    if ((int)words.size()!=size) return 3;
    std::vector<std::array<int,4>> next(width);
    for (int j=0; j<width; ++j) for (int s=0; s<4; ++s) {
        next[j][s]=rank[action(s,words[j],bits)];
        if (std::abs(next[j][s]-j)>1) return 4;
    }
    std::vector<double> pair(width*width), tmp(width*width), out(width*width);
    std::vector<double> single(width), one_out(width);
    pair[0]=single[0]=1;
    std::cout<<"t\trefresh\ttv\tmass_error\tmax_marginal_error\n"<<std::setprecision(12);
    for (int t=0; t<=horizon; ++t) {
        if ((t && (t & (t-1))==0) || t==horizon) {
            double tv=0,mass=0,maxerr=0;
            for (int i=0; i<=t; ++i) {
                double row=0;
                for (int j=0; j<=t; ++j) {
                    const double p=pair[i*width+j];
                    tv+=std::abs(p-single[i]*single[j]);
                    row+=p;
                }
                maxerr=std::max(maxerr,std::abs(row-single[i]));
                mass+=row;
            }
            if (std::abs(mass-1)>1e-11 || maxerr>1e-11) return 5;
            std::cout<<t<<'\t'<<rho<<'\t'<<tv/2<<'\t'<<std::abs(mass-1)<<'\t'<<maxerr<<std::endl;
        }
        if (t==horizon) break;
        std::fill(tmp.begin(),tmp.end(),0);
        std::fill(out.begin(),out.end(),0);
        std::fill(one_out.begin(),one_out.end(),0);
        for (int i=0; i<=t; ++i) {
            for (int s=0; s<4; ++s) one_out[next[i][s]]+=single[i]/4;
            for (int j=0; j<=t; ++j) {
                const double w=pair[i*width+j]/4;
                for (int s=0; s<4; ++s) {
                    out[next[i][s]*width+next[j][s]]+=(1-rho)*w;
                    tmp[next[i][s]*width+j]+=rho*w;
                }
            }
        }
        for (int i=0; i<=t+1; ++i) for (int j=0; j<=t; ++j)
            for (int s=0; s<4; ++s) out[i*width+next[j][s]]+=tmp[i*width+j]/4;
        pair.swap(out);
        single.swap(one_out);
    }
}

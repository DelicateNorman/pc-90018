// Forward propagation of upper weights, in units of 2^-44.
#include <cstdint>
#include <iostream>
#include <limits>
using U=uint64_t;
using W=unsigned __int128;
constexpr U S=U(1)<<44;
constexpr int d=80;
U x[d+1][d+1],y[d+1][d+1],same[d+1][d+1],flip[d+1];
int main() {
    for (int a=1;a<=d;a++) {
        for (int b=0;b<=d;b++)
            if (!(std::cin>>same[a][b]) || same[a][b]>S+2) return 1;
        if (!(std::cin>>flip[a]) || flip[a]>S+2) return 1;
    }
    auto add=[](U& out,U v,U k){
        W sum=out+((W(v)*k+S-1)>>44);
        if (sum>std::numeric_limits<U>::max()) std::exit(2);
        out=U(sum);
    };
    x[1][0]=S;
    for (int i=1;i<68000;i++) {
        for(int a=1;a<=d;a++) for(int b=0;b<=d;b++) {
            add(y[std::min(d,a+1)][b],x[a][b],same[a][b]);
            add(y[1][a],x[a][b],flip[a]);
        }
        for(int a=1;a<=d;a++) for(int b=0;b<=d;b++) {
            x[a][b]=y[a][b];
            y[a][b]=0;
        }
    }
    U sum=0;
    for(int a=1;a<=d;a++) for(int b=0;b<=d;b++) add(sum,x[a][b],S);
    std::cout<<sum<<"\n";
}

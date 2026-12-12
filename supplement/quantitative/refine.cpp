#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
using RowSet=std::array<int,8>;
int h(const RowSet& r,int i,int j){return 1-2*((r[i]>>j)&1);}
int grad(const RowSet& r,int i,int j,int b){
    return (h(r,i,i^b)*h(r,j,i^b)-h(r,j,j^b)*h(r,i,j^b))/2;
}
// Establish that disjoint triples force Z into the span of F and G.
// After subtracting the combination on two pivot edges, propagate its zeros.
bool span(const RowSet& r){
    int f[28],g[28],e[28],b=0;
    for(int i=0;i<8;i++)for(int j=0;j<i;j++){
        f[b]=grad(r,i,j,0);g[b]=grad(r,i,j,1);e[b++]=(1<<i)|(1<<j);
    }
    auto independent=[&](int i,int j){return !(e[i]&e[j]) && f[i]*g[j]!=f[j]*g[i];};
    unsigned closed[256]{};
    for(int x=0;x<256;x++)for(int k=0;k<28;k++)if(!(e[k]&x))closed[x]|=1u<<k;
    unsigned all=(1u<<28)-1;
    for(int i=0;i<28;i++)for(int j=0;j<i;j++)if(independent(i,j)){
        unsigned z=(1u<<i)|(1u<<j),w=0;
        while(w!=z){
            w=z;
            for(int u=0;u<28;u++)if(z>>u&1)for(int v=0;v<u;v++)
                if((z>>v&1)&&independent(u,v))z|=closed[e[u]|e[v]];
            if(z==all)return true;
        }
    }
    return false;
}
bool pairtest(const RowSet& r){
    int bad=0;
    for(int i=0;i<8;i+=2)bad+=grad(r,i,i+1,0)!=0;
    if(bad<3)return false;
    if(bad==3){
        bool extra=false;
        for(int i=0;i<8;i+=2)if(grad(r,i,i+1,0))
            for(int j=0;j<8;j+=2)if(!grad(r,j,j+1,0))
                extra|=h(r,i,j)*h(r,i+1,j)*h(r,i,j+1)*h(r,i+1,j+1)<0;
        if(!extra)return false;
    }
    auto use=[&](int i,int j){return std::abs(grad(r,i,j,0)+grad(r,i,j,1));};
    int mask=0;
    auto test=[&](int a,int b){
        mask|=(1<<(a+b))|(1<<std::abs(a-b));
    };
    for(int k=0;k<16;k++){
        int a=k&1,b=2+(k>>1&1),c=4+(k>>2&1),d=6+(k>>3&1);
        test(use(a,b),use(c,d));
        test(use(a,c),use(b,d));
        test(use(a,d),use(b,c));
        if((mask&7)==7)return span(r);
    }
    return false;
}
int main(){
    int count=0,worst=0,x;
    while(std::cin>>x){
        RowSet r{};
        for(int i=0;i<8;i++)for(int j=0;j<8;j++){
            if((i||j)&&!(std::cin>>x))throw std::logic_error("short row");
            if(x!=1&&x!=-1)throw std::logic_error("invalid sign");
            r[i]|=(x<0)<<j;
        }
        for(int& row:r)if(((row>>1)^(row>>2))&1)row^=6;
        std::sort(r.begin(),r.end());
        int tries=1;
        while(!pairtest(r)){
            if(!std::next_permutation(r.begin(),r.end())){
                std::cerr<<"failed index "<<count<<"\n";
                return 1;
            }
            tries++;
        }
        for(int i=0;i<8;i++)for(int j=0;j<8;j++)std::cout<<h(r,i,j)<<(i+j==14?'\n':' ');
        worst=std::max(tries,worst);
        count++;
    }
    std::cerr<<"refined="<<count<<" worst="<<worst<<"\n";
}

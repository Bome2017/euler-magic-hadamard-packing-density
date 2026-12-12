// Local combinatorial certificate. No classification of ambient Hadamard matrices.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using Four = std::array<int,4>;
using Eight = std::array<int,8>;
constexpr int top[]={0,15,51,60}; // even patterns modulo negation, doubled
int s(int r,int j){return 1-2*((r>>j)&1);}
int norm(int r){return std::min(r,r^255);}
int key(Four x){
    std::sort(x.begin(),x.end());
    return ((x[0]*128+x[1])*128+x[2])*128+x[3];
}
void require(bool ok,const char *msg){if(!ok)throw std::logic_error(msg);}
using Map = std::array<int,128>;
std::vector<Map> transformations(){
    std::vector<Map> maps;
    Four p{0,1,2,3};
    do {
        for(int flips=0;flips<16;flips++) for(int signs:top){
            Map m;
            for(int x=0;x<128;x++){
                int y=signs;
                for(int j=0;j<8;j++){
                    int src=2*p[j/2]+((j&1)^((flips>>(j/2))&1));
                    y^=((x>>src)&1)<<j;
                }
                m[x]=norm(y);
            }
            require(key({m[0],m[15],m[51],m[60]})==key({0,15,51,60}),"top");
            maps.push_back(m);
        }
    }while(std::next_permutation(p.begin(),p.end()));
    return maps;
}
int minor(int x,int i){return (s(x,2*i)-s(x,2*i+1))/2;}
int det(Four rows){
    int a[4][4];
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)a[i][j]=minor(rows[i],j);
    // Laplace expansion along the first two rows
    int sum=0;
    for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
        int k=0,l=3;
        while(k==i||k==j)k++;
        while(l==i||l==j)l--;
        sum+=((i+j)%2?1:-1)*(a[0][i]*a[1][j]-a[0][j]*a[1][i])*
                             (a[2][k]*a[3][l]-a[2][l]*a[3][k]);
    }
    return sum;
}
struct Edge {int ends,d,a;};
bool robust(const Eight &r){
    Edge edges[28];
    int count=0;
    auto g=[&](int i,int j,int flip){
        return (s(r[i],i^flip)*s(r[j],i^flip)-s(r[j],j^flip)*s(r[i],j^flip))/2;
    };
    for(int i=0;i<8;i++)for(int j=0;j<i;j++){
        int d=g(i,j,0),a=g(i,j,1);
        if(d||a)edges[count++]={(1<<i)|(1<<j),d,a};
    }
    for(int i=0;i<8;i++)for(int j=0;j<i;j++){
        int del=(1<<i)|(1<<j);
        bool ok=false;
        for(int b=0;b<count&&!ok;b++){
            Edge x=edges[b];
            if(del&x.ends)continue;
            for(int c=0;c<b;c++){
                Edge y=edges[c];
                if(((del|x.ends)&y.ends)==0&&x.d*y.a!=x.a*y.d){ok=true;break;}
            }
        }
        if(!ok)return false;
    }
    return true;
}
int main(){
    const auto maps=transformations();
    std::vector<bool> seen(1<<28);
    int total=0,good=0,orbits=0,worst=0;
    for(int a=0;a<128;a++)for(int b=0;b<a;b++)
    for(int c=0;c<b;c++)for(int d=0;d<c;d++){
        total++;
        Four x{d,c,b,a};
        if(!det(x))continue;
        good++;
        if(seen[key(x)])continue;
        orbits++;
        for(const auto &m:maps)seen[key({m[d],m[c],m[b],m[a]})]=true;
        Eight r{0,15,51,60,d,c,b,a};
        std::sort(r.begin(),r.end());
        int tries=1;
        while(!robust(r)){
            require(std::next_permutation(r.begin(),r.end()),"no robust ordering");
            tries++;
        }
        worst=std::max(tries,worst);
        for(int row:r)for(int j=0;j<8;j++)std::cout<<s(row,j)<<' ';
        std::cout<<'\n';
    }
    std::cerr<<"sets="<<total<<" nonsingular="<<good<<" orbits="<<orbits<<" max_tries="<<worst<<"\n";
}

// General (nonskew) version of San's quaternionic localization check.
// Same integral conjugation, prime, generators and tests as
// skew-flagship/input/hadamard_euler_quaternionic_localization.cpp (sha256 84625c79...).
// Difference: the local 8x8 block X is an arbitrary sign matrix (pairs (0,1),(2,3),(4,5),(6,7)).
// Diagonal observation is X_ii (KX)_ii, antidiagonal X_{i,i^1} (KX)_{i,i^1}; for unit diagonal this is
// exactly San's formula.
// Modes:  ./general_local skew            replay all 2^18 normalized skew patterns (residues must match San's)
//         ./general_local random N seed   N random normalized general patterns
//         ./general_local stdin           one pattern per line: 64 entries +-1 row-major; prints code per line
// Codes: 0 pass, 1 zero tangent (d x a = 0), 2 pencil not squarefree of degree 4, 3 no chart, 4 torsion test fail. 6 (STRICT=1 only) q_D(w)=0 or w_3=0.
#include <array>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <string>
#include <random>
#include <cstring>
#include <cstdlib>
using Z=std::int64_t;
constexpr Z p=1000000009, h=5510, A0=-971919991, B0=235311600;
using V=std::array<Z,3>;
using M3=std::array<V,3>;
using M4=std::array<std::array<Z,4>,4>;
using M8=std::array<std::array<Z,8>,8>;
using M16=std::array<std::array<Z,16>,16>;
using Poly=std::vector<Z>;
Z mod(Z x){ x%=p; return x<0?x+p:x; }
Z mul(Z x,Z y){ return mod(x*y); }
Z inv(Z x){ if(!x)throw std::logic_error("inverse of zero"); Z r=1; for(Z k=p-2;k;k/=2){if(k%2)r=mul(r,x);x=mul(x,x);}return r; }
void require(bool x,const char* msg){if(!x)throw std::logic_error(msg);}
Z dot(V a,V b){Z s=0;for(int i=0;i<3;i++)s=mod(s+a[i]*b[i]);return s;}
V lin(Z a,V u,Z b,V v){for(int i=0;i<3;i++)u[i]=mod(a*u[i]+b*v[i]);return u;}
V cross(V u,V v){return {mod(u[1]*v[2]-u[2]*v[1]),mod(u[2]*v[0]-u[0]*v[2]),mod(u[0]*v[1]-u[1]*v[0])};}
bool zero(V x){return x==V{};}
bool same(V x,V y){return !zero(x)&&!zero(y)&&zero(cross(x,y));}
V mv(M3 a,V v){return {dot(a[0],v),dot(a[1],v),dot(a[2],v)};}
Z quad(M3 a,V v){return dot(v,mv(a,v));}
int term(char c,int i,int j){if(c=='I')return i==j;if(c=='Z')return i==j?1-2*i:0;if(c=='X')return i!=j;if(c=='J')return i!=j?1-2*i:0;throw std::logic_error("bad letter");}
M8 generator(const char* word){M8 k{};for(int i=0;i<8;i++)for(int j=0;j<8;j++){Z v=1;for(int b=0;b<3;b++)v*=term(word[2-b],(i>>b)&1,(j>>b)&1);k[i][j]=v;}return k;}
std::array<M8,3> init(){
 require(A0*A0+B0*B0==p*p,"Pythagorean identity");
 const Z O[4][4]={{5399,-253,-563,-911},{827,2431,4691,1327},{-671,-1033,2057,-4961},{277,-4829,1951,1777}};
 for(int i=0;i<4;i++)for(int j=0;j<4;j++){Z s=0;for(int k=0;k<4;k++)s+=O[i][k]*O[j][k];require(s==(i==j?h*h:0),"O Gram");}
 std::array<M8,3> base={generator("JJJ"),generator("JIZ"),generator("JIX")};
 const int order[16]={0,1,2,4,8,10,12,11,3,5,6,7,9,13,14,15};
 M16 M{};for(int i=0;i<4;i++){M[i][order[i]]=mod(h*A0);M[i][order[4+i]]=mod(h*B0);for(int j=0;j<4;j++){M[4+j][order[i]]=mod(B0*O[j][i]);M[4+j][order[4+i]]=mod(-A0*O[j][i]);}}
 std::array<M8,3> T{};
 for(int r=0;r<3;r++)for(int i=0;i<8;i++)for(int j=0;j<8;j++){Z s=0;for(int k=0;k<16;k++)for(int l=0;l<16;l++)if(k/8==l/8 && base[r][k%8][l%8])s=mod(s+mul(M[i][k],M[j][l])*base[r][k%8][l%8]);T[r][i][j]=s;}
 return T;
}
Poly pencil(M4 D,M4 A){Poly out(5);std::array<int,4> perm{0,1,2,3};do{int sign=1;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(perm[i]>perm[j])sign=-sign;Poly v{mod(sign)};for(int i=0;i<4;i++){Poly w(v.size()+1);for(size_t k=0;k<v.size();k++){w[k]=mod(w[k]-A[i][perm[i]]*v[k]);w[k+1]=mod(w[k+1]+D[i][perm[i]]*v[k]);}v=w;}for(int j=0;j<5;j++)out[j]=mod(out[j]+v[j]);}while(std::next_permutation(perm.begin(),perm.end()));return out;}
void trim(Poly& a){while(!a.empty()&&!a.back())a.pop_back();}
Poly rem(Poly a,Poly b){trim(a);trim(b);require(!b.empty(),"zero divisor");const Z r=inv(b.back());while(a.size()>=b.size()){Z c=mul(a.back(),r);size_t k=a.size()-b.size();for(size_t j=0;j<b.size();j++)a[k+j]=mod(a[k+j]-c*b[j]);trim(a);}return a;}
bool sqfree4(Poly a){if(a.size()!=5||!a[4])return false;Poly b(4);for(int i=1;i<5;i++)b[i-1]=mod(i*a[i]);while(!b.empty()){Poly c=rem(a,b);a=b;b=c;}return a.size()==1;}
struct Cubic{
 V d,a;M3 D,A;
 Z f(V u)const{return mod(mul(quad(D,u),dot(a,u))-mul(quad(A,u),dot(d,u)));}
 V grad(V u)const{return lin(1,lin(mod(2*dot(a,u)),mv(D,u),quad(D,u),a),-1,lin(mod(2*dot(d,u)),mv(A,u),quad(A,u),d));}
 V third(V P,V Q)const{
 require(!zero(P)&&!zero(Q)&&!f(P)&&!f(Q),"points off cubic");
 V R;
 if(!same(P,Q)){Z u=f(lin(1,P,1,Q)),v=f(lin(1,P,-1,Q));R=lin(mod(-u-v),P,mod(u-v),Q);}
 else{V g=grad(P),U{};for(int i=0;i<3;i++){V e{};e[i]=1;V z=cross(g,e);if(!zero(z)&&!same(z,P)){U=z;break;}}require(!zero(U),"bad tangent");Z u=f(lin(1,P,1,U)),v=f(lin(1,P,-1,U));R=lin(mod(u-v),P,mod(-u-v),U);}
 require(!zero(R)&&!f(R),"third intersection");return R;
 }
};
static std::array<M8,3> T;
static std::array<Z,4> sums{};
// returns failure code
int check(const int H[8][8]){
  std::array<V,8> D{},A{};V d{},a{};
  for(int i=0;i<8;i++)for(int r=0;r<3;r++){for(int j=0;j<8;j++){D[i][r]=mod(D[i][r]+T[r][i][j]*H[j][i]*H[i][i]);A[i][r]=mod(A[i][r]+T[r][i][j]*H[j][i^1]*H[i][i^1]);}d[r]=mod(d[r]+D[i][r]);a[r]=mod(a[r]+A[i][r]);}
  M4 GD{},GA{};Cubic C{d,a,{},{}};for(int r=0;r<3;r++){GD[0][r+1]=GD[r+1][0]=d[r];GA[0][r+1]=GA[r+1][0]=a[r];for(int s=0;s<3;s++){for(int i=0;i<8;i++){C.D[r][s]=mod(C.D[r][s]+D[i][r]*D[i][s]);C.A[r][s]=mod(C.A[r][s]+A[i][r]*A[i][s]);}GD[r+1][s+1]=C.D[r][s];GA[r+1][s+1]=C.A[r][s];}}
  V O=cross(d,a);if(zero(O))return 1;
  auto poly=pencil(GD,GA);if(!sqfree4(poly))return 2;
  Z qd=quad(C.D,O),qa=quad(C.A,O);if(!qd&&!qa)return 3;
  if(getenv("STRICT")&&(!qd||!O[2]))return 6; // original chart conditions: q_D(w)!=0 and w_3!=0
  if(C.f(O))return 5; // cannot happen
  V tau=C.third(O,O),cur=tau;
  bool pass=!same(cur,O);for(int k=2;k<=12&&pass;k++){cur=C.third(O,C.third(cur,tau));pass=!same(cur,O);}
  if(!pass)return 4;
  sums[0]=mod(sums[0]+O[2]);sums[1]=mod(sums[1]+qd);sums[2]=mod(sums[2]+poly[4]);sums[3]=mod(sums[3]+qa);
  return 0;
}
int main(int argc,char**argv){
 T=init();
 std::string mode=argc>1?argv[1]:"skew";
 if(mode=="skew"){
  long cnt[6]{};
  for(int mask=0;mask<(1<<18);mask++){
   int H[8][8]{},bits=0;for(int i=0;i<8;i++){H[i][i]=1;for(int j=i+1;j<8;j++){H[i][j]=(i==0||j==(i^1))?1:1-2*((mask>>bits++)&1);H[j][i]=-H[i][j];}}
   cnt[check(H)]++;
  }
  std::cout<<"skew patterns: pass="<<cnt[0]<<" tangent="<<cnt[1]<<" pencil="<<cnt[2]<<" chart="<<cnt[3]<<" torsion="<<cnt[4]<<"\n";
  std::cout<<"diagnostic residues:";for(Z s:sums)std::cout<<" "<<s;std::cout<<"\n";
 } else if(mode=="random"){
  long N=std::stol(argv[2]);std::mt19937_64 rng(std::stoull(argv[3]));long cnt[6]{};
  for(long t=0;t<N;t++){int H[8][8];for(int i=0;i<8;i++)for(int j=0;j<8;j++)H[i][j]=(i==j||i==0)?1:(rng()&1?1:-1);cnt[check(H)]++;}
  std::cout<<"random general patterns N="<<N<<": pass="<<cnt[0]<<" tangent="<<cnt[1]<<" pencil="<<cnt[2]<<" chart="<<cnt[3]<<" torsion="<<cnt[4]<<"\n";
 } else if(mode=="stdin"){
  int H[8][8];
  while(true){bool ok=true;for(int i=0;i<8&&ok;i++)for(int j=0;j<8&&ok;j++){if(!(std::cin>>H[i][j]))ok=false;}if(!ok)break;std::cout<<check(H)<<"\n";}
 }
 return 0;
}

#include <bits/stdc++.h>
using namespace std;
using I=int64_t;
// Independent occupancy: packed 512x512 pages, no shell cache.
using Block=array<uint64_t,1024>;
static unique_ptr<Block> page[8192][8192];
bool site(int x,int y,bool add=false){
  x+=1048576;y+=1048576;
  if(unsigned(x)>=2097152||unsigned(y)>=2097152)throw runtime_error("extent");
  auto &b=page[x>>8][y>>8];if(!b){if(!add)return false;b=make_unique<Block>();}
  auto &word=(*b)[(x&255)*4+((y&255)>>6)];auto mask=uint64_t(1)<<(y&63);
  bool was=word&mask;if(add)word|=mask;return was;
}
int main(int argc,char**argv){
 if(argc!=3)return 1;
 ifstream in(argv[1],ios::binary);ofstream out(argv[2],ios::binary);out.exceptions(ios::badbit|ios::failbit);
 string line;getline(in,line);if(line!="id,a,b,h_after,neighbors_before,attempts,escapes,steps,rejected_words")return 2;
 I n=0,h=0,total=0,tries=0,rejected=0;
 while(getline(in,line)){
  const char* p=line.data();const char* end=p+line.size();I a[9];for(int i=0;i<9;i++){auto r=from_chars(p,end,a[i]);if(r.ec!=errc{}||(i<8?(r.ptr==end||*r.ptr!=','):r.ptr!=end))return 3;p=r.ptr+(i<8);}
  I x=a[1],y=a[2];if(x<=-1048576||x>=1048575||y<=-1048576||y>=1048575)return 4;
  int c=0;for(int i=-1;i<=1;i++)for(int j=-1;j<=1;j++)if(i*i+i*j+j*j==1)c+=site(x+i,y+j);
  h=max(h,x*x+x*y+y*y);if(a[0]!=n||a[3]!=h||c!=a[4]||a[5]!=a[6]+bool(n)||a[6]<0||a[7]<a[5]||a[8]<0||(n?!c:(h||a[5]||a[7]||a[8]))||site(x,y,true)){cerr<<"first mismatch "<<n;return 5;}
  int32_t v[2]={int32_t(x),int32_t(y)};out.write((char*)v,8);n++;total+=a[7];tries+=a[5];rejected+=a[8];
 }
 out.close();cout<<n<<' '<<h<<' '<<total<<' '<<tries<<' '<<rejected<<endl;return !in.eof();
}

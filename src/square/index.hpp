#pragma once
#include "core.hpp"
#include <immintrin.h>
// Allocate in slabs. Queries never allocate; mutation only after the barrier.
struct Leaf { U occ[64]{}, shell[64]{}; };
struct Directory { unsigned ids[256]{}; };
struct Index {
  static constexpr int R=1048576, levels=13, W=2048;
  static constexpr unsigned active=(1u<<levels)-1;
  vector<unique_ptr<Directory>> dirs;
  vector<unique_ptr<Leaf[]>> slabs;
  unsigned allocated=0;
  // 128x128 bit pages. Page zero stays empty. Reserve address space only.
  alignas(64) int offset[16]{}, shift[16]{}, row[16]{};
  vector<int> pages;
  unsigned next=512;
  int *bits=nullptr;
  Index():dirs(W*W){
    int total=0;
    for(int i=0;i<levels;i++) {
      offset[i]=total; shift[i]=3+i; row[i]=max(0,11-i);
      total+=1<<(2*row[i]);
    }
    pages.resize(total);
    bits=(int*)VirtualAlloc(nullptr, U(1)<<33, MEM_RESERVE,PAGE_READWRITE);
    if(!bits) throw runtime_error("bit arena reservation failed");
    try {commit(0);} catch(...) {VirtualFree(bits,0,MEM_RELEASE);throw;}
  }
  ~Index(){if(bits) VirtualFree(bits,0,MEM_RELEASE);}
  void commit(unsigned word){
    if(!VirtualAlloc(bits+word,1u<<20,MEM_COMMIT,PAGE_READWRITE))
      throw runtime_error("bit arena commit failed");
  }
  static unsigned tile(int x,int y){return (x>>10)*W+(y>>10);}
  static unsigned slot(int x,int y){return ((x>>6)&15)*16+((y>>6)&15);}
  Leaf& leaf(unsigned id) const {return slabs[(id-1)>>10][(id-1)&1023];}
  Leaf& ensure(P p){
    int x=p.a+R,y=p.b+R;
    if(unsigned(x)>=2*R||unsigned(y)>=2*R) throw runtime_error("leaf extent exceeded");
    auto &dir=dirs[tile(x,y)];if(!dir)dir=make_unique<Directory>();
    auto &id=dir->ids[slot(x,y)];
    if(!id){if(!(allocated&1023))slabs.push_back(make_unique<Leaf[]>(1024));id=++allocated;}
    return leaf(id);
  }
  int state(P p)const{
    int x=p.a+R,y=p.b+R;
    if(unsigned(x)>=2*R||unsigned(y)>=2*R)return 0;
    auto dir=dirs[tile(x,y)].get();if(!dir)return 0;
    auto id=dir->ids[slot(x,y)];if(!id)return 0;
    const auto &t=leaf(id);U mask=U(1)<<(y&63);
    return t.occ[x&63]&mask?2:t.shell[x&63]&mask?1:0;
  }
  bool has(P p)const{return state(p)==2;}
  unsigned page(int i,int a,int b)const{return offset[i]+((a>>7)<<row[i])+(b>>7);}
  static unsigned local(int a,int b){return ((a&127)<<7)|(b&127);}
  // Stable logical address, including when the page has not yet been allocated.
  U token(int i,int a,int b)const{return (U(page(i,a,b))<<14)|local(a,b);}
  bool hit(U key)const{return (unsigned(bits[pages[key>>14]+((key>>5)&511)])>>(key&31))&1;}
  void put(P p){
    auto &t=ensure(p);U mask=U(1)<<(p.b&63);
    t.occ[p.a&63]|=mask;t.shell[p.a&63]&=~mask;
    for(P d:D){P v=p+d;if(!has(v))ensure(v).shell[v.a&63]|=U(1)<<(v.b&63);}
    for(int i=0;i<levels;i++){
      int w=2*R>>shift[i],a=(p.a+R)>>shift[i],b=(p.b+R)>>shift[i];
      for(int u=max(0,a-1);u<=min(w-1,a+1);u++)for(int v=max(0,b-1);v<=min(w-1,b+1);v++){
        auto &base=pages[page(i,u,v)];
        if(!base){
          if(next>=(1u<<31))throw runtime_error("page index exhausted");
          if(!(next&((1u<<18)-1)))commit(next);
          base=int(next);next+=512;
        }
        unsigned k=local(u,v);bits[base+(k>>5)]|=1u<<(k&31);
      }
    }
  }
  int scalar(P p)const{
    int x=clamp(p.a+R,0,2*R-1),y=clamp(p.b+R,0,2*R-1);
    for(int i=0;i<levels;i++)if(hit(token(i,x>>shift[i],y>>shift[i])))return i-1;
    return levels-1;
  }
  __attribute__((target("avx512f"),noinline)) int vectorLevel(P p)const{
    auto s=_mm512_load_si512(shift),zero=_mm512_setzero_si512();
    auto a=_mm512_srlv_epi32(_mm512_set1_epi32(clamp(p.a+R,0,2*R-1)),s);
    auto b=_mm512_srlv_epi32(_mm512_set1_epi32(clamp(p.b+R,0,2*R-1)),s);
    auto pg=_mm512_add_epi32(_mm512_load_si512(offset),_mm512_add_epi32(
      _mm512_sllv_epi32(_mm512_srli_epi32(a,7),_mm512_load_si512(row)),_mm512_srli_epi32(b,7)));
    auto base=_mm512_mask_i32gather_epi32(zero,active,pg,pages.data(),4);
    auto low=_mm512_set1_epi32(127);
    auto word=_mm512_add_epi32(base,_mm512_add_epi32(_mm512_slli_epi32(_mm512_and_si512(a,low),2),_mm512_srli_epi32(_mm512_and_si512(b,low),5)));
    auto data=_mm512_mask_i32gather_epi32(zero,active,word,bits,4);
    auto mask=_mm512_sllv_epi32(_mm512_set1_epi32(1),_mm512_and_si512(b,_mm512_set1_epi32(31)));
    return __builtin_ctz(unsigned(_mm512_test_epi32_mask(data,mask))|(1u<<levels))-1;
  }
};

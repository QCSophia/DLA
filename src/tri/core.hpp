#pragma once
#define NOMINMAX

#include <bits/stdc++.h>
#include <windows.h>
using namespace std;
namespace fs = std::filesystem;
using U = uint64_t;
using I = int64_t;
using Clock = chrono::steady_clock;
void need(bool b, string why = "invariant") {
  if (!b)
    throw runtime_error(why);
}
string readall(fs::path p) {
  ifstream f(p, ios::binary);
  need(bool(f), "missing " + p.string());
  return {istreambuf_iterator<char>(f), {}};
}
void safe(fs::path p) {
  for (auto t = fs::absolute(p).lexically_normal();; t = t.parent_path()) {
    auto a = GetFileAttributesW(t.c_str());
    if (a != INVALID_FILE_ATTRIBUTES) {
      need(!(a & FILE_ATTRIBUTE_REPARSE_POINT), "link");
      if (fs::is_regular_file(t))
        need(fs::hard_link_count(t) == 1, "hardlink");
    }
    if (t == t.root_path())
      break;
  }
}
void save(fs::path p, string s) {
  auto t = p;
  t += ".tmp";
  safe(p);
  safe(t);
  need(!fs::exists(t), "preserve stale tmp");
  ofstream f(t, ios::binary);
  f << s;
  f.close();
  need(f.good() && readall(t) == s, "write check");
  need(MoveFileExW(t.c_str(), p.c_str(),
                   MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH),
       "commit");
}
struct P {
  int a = 0, b = 0;
  P operator+(P t) const { return {a + t.a, b + t.b}; }
  bool operator<(P t) const { return tie(a, b) < tie(t.a, t.b); }
  bool operator==(P t) const { return a == t.a && b == t.b; }
};
constexpr P D[]={{1,0},{0,1},{-1,1},{-1,0},{0,-1},{1,-1}};
constexpr double rt=1.7320508075688772935,tau=6.2831853071795864769;
I q(P p){I a=p.a,b=p.b;return a*a+a*b+b*b;}
double X(P p){return p.a+p.b*.5;}double Y(P p){return rt*p.b*.5;}
int scale(I h){I l=sqrt(h);while(l*l<h)++l;while(l&&(l-1)*(l-1)>=h)--l;return max<I>(4,l);}
P project(double x,double y){double b=2*y/rt;int i=floor(x-b*.5),j=floor(b);P z;double best=INFINITY;
 for(int a=i-1;a<=i+2;a++)for(int k=j-1;k<=j+2;k++){P p{a,k};double u=X(p)-x,v=Y(p)-y,d=u*u+v*v;if(d<best){best=d;z=p;}}return z;}
constexpr U salt=0x9E3779B97F4A7C15ULL;
double unit(U x){return (x>>11)*0x1p-53;}
P launch(mt19937_64& g,int l){double r=(2+2*unit(g()))*l;double t=tau*unit(g());return project(r*cos(t),r*sin(t));}
template<class G> int direction(G& g,U& reject){for(;;){unsigned w=g()>>32;if(w<4294967292u)return w%6;++reject;}}
template <class B> int countN(B &b, P p) {
  int n = 0;
  for (P d : D)
    n += b.has(p + d);
  return n;
}
const string header =
    "id,a,b,h_after,neighbors_before,attempts,escapes,steps,rejected_words\n";
U num(string s) {
  need(!s.empty() && s.find_first_not_of("0123456789") == string::npos,
       "unsigned integer required");
  return stoull(s);
}
map<string, string> args(int argc, char **argv, string allow) {
  map<string, string> a;
  for (int i = 2; i < argc; i += 2) {
    string k = argv[i];
    need(i + 1 < argc && allow.find(" " + k + " ") != string::npos &&
             !a.count(k),
         "bad option " + k);
    a[k] = argv[i + 1];
  }
  return a;
}

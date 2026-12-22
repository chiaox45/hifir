# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Generate a research-only overlay, using the audited stock capture."""

import runpy
import sys
from pathlib import Path

runpy.run_path("observe.py")
out = Path(sys.argv[1])
p = out / "research/replay/stock.cpp"
s = p.read_text()
s = s.replace(
    "    if (rel <= tol) return true;",
    '    if (std::getenv("CALIBRATE")) return rel<=tol;\n    if (rel <= tol) return true;',
)
s = (
    s[: s.index("  return 0;  // Factorization only")]
    + r"""
  audit.solve(n);
  auto root=dir.parent_path();
  auto val0=read_array<double>(root/"val.f64",std::filesystem::file_size(root/"val.f64")/8);
  auto ptr0=read_array<std::ptrdiff_t>(root/"ptr.i64",n+1);
  auto col0=read_array<int>(root/"col.i32",val0.size());
  Matrix orig(n,ptr0.data(),col0.data(),val0.data(),true);
  struct Wrap {
    hif::DefaultHIF& G;
    std::vector<int> planes;
    bool conj;
    mutable double apply=0, mapping=0;
    void rotate(Vec& x, bool tr) const {
      constexpr double c=0x1.6a09e667f3bcdp-1;
      for(size_t k=0;k<planes.size();k+=2){
        int i=planes[k], j=planes[k+1];
        double a=x[i], b=x[j];
        x[i]=(tr?a+b:a-b)*c;
        x[j]=(tr?b-a:a+b)*c;
      }
    }
    void solve(const Vec& v, Vec& z) const {
      auto a=Clock::now();
      Vec h(v.size());
      std::copy_n(v.cbegin(),v.size(),h.begin());
      rotate(h,true);
      if(conj) rotate(h,false);
      auto b=Clock::now();
      G.solve(h,z);
      auto c=Clock::now();
      if(conj) rotate(z,true);
      rotate(z,false);
      apply+=std::chrono::duration<double>(c-b).count();
      mapping+=std::chrono::duration<double>(b-a+Clock::now()-c).count();
    }
  };
  auto run=[&](std::string code,bool conj,int loads) {
    auto planes=root/code/"planes";
    Wrap H{G,read_array<int>(planes,std::filesystem::file_size(planes)/4),conj};
    for(int k=0;k<loads;++k){
      auto key=code+std::to_string(k);
      std::cout<<"begin "<<key<<std::endl;
      auto load=read_array<double>(root/("b"+std::to_string(k)),n);
      std::copy_n(load.data(),n,b.begin());
      H.apply=H.mapping=0;
      auto begin=Clock::now();
      bool ok=solve(orig,H,b,x,[&](int i,const Vec& v){order_probe::dump(key+"-"+std::to_string(i)+".x",v);});
      std::cout<<"finish "<<key<<" "<<ok<<" "<<std::chrono::duration<double>(Clock::now()-begin).count()<<" "<<H.apply<<" "<<H.mapping<<std::endl;
    }
    Vec z(n);
    auto probes=read_array<double>(root/"probes",12*n);
    for(int j=0;j<12;++j){
      std::copy_n(probes.data()+j*n,n,b.begin());
      H.solve(b,z);
      order_probe::dump(code+std::to_string(j)+".g",z);
    }
  };
  if(std::getenv("CALIBRATE")){
    run("B",false,1);
    run("R",true,1);
    run("S",true,1);
  }else run(dir.filename().string(),false,3);
  return 0;
"""
    + s[s.index("} catch (const std::exception& e)") :]
)
p.write_text(s)
p = out / "research/order/Probe.hpp"
p.parent.mkdir(exist_ok=True)
s = Path("research/order/Probe.hpp").read_text()
s = s.replace(
    "  if (level == 1 && !plan.empty()) {",
    r"""
  if(level==1 && std::getenv("TARGET")){
    check(m==178802 && a.nrows()==201603);
    std::vector<int> x(a.nrows()), y(a.nrows());
    for(auto axis:{"p","q"}){
      std::ifstream f(std::string(std::getenv("TARGET"))+"/amd-"+axis+".i32",std::ios::binary);
      check(bool(f.read(reinterpret_cast<char*>((*axis=='p'?x:y).data()),x.size()*4)));
    }
    for(Size i=0;i<x.size();++i){
      auto j=Size(p.inv(x[i]));
      check((i<m?j<m:j==i) && q[j]==y[i]);
    }
    for(Size i=0;i<m;++i){p[i]=x[i];q[i]=y[i];}
    p.build_inv();q.build_inv();
    for(Size i=0;i<x.size();++i)check(p[i]==x[i] && q[i]==y[i]);
  }
  if (level == 1 && !plan.empty()) {""",
)
p.write_text(s)


"""
    runtests(funcname)

Run tests on the functions. Use `funcname="all"` for testing all functions 
at once, or use the name of a function for testing that specific function
only, e.g., `funcname="variogram1D"`.

Modified June 29, 2026 -- Created February 10, 2026

"""
function runtests(funcname)

str=("--------- Test for coord2dist -----------")

if isequal(funcname,"coord2dist") || isequal(funcname,"all") println(str)

  c1=0;
  c2=[0;1;2];
  D=coord2dist(c1,c2); display(D);

  c1=[0;0];
  c2=[0;1;2];
  D=coord2dist(c1,c2); display(D);

  c1=[0 0];
  c2=[1 0];
  D=coord2dist(c1,c2); display(D);

  c1=[0 0];
  c2=[[1 0];[1 1];[1 2]];
  D=coord2dist(c1,c2); display(D);

  c1=[[0 0];[0 1]];
  c2=[[1 0];[1 1];[1 2]];
  D=coord2dist(c1,c2); display(D);
  D=coord2dist(c1,c2;st=false); display(D);
  (Ds,Dt)=coord2dist(c1,c2;st=true); 
  display(Ds); display(Dt);

end

str=("--------- Test for neighbours -----------")

if isequal(funcname,"neighbours") || isequal(funcname,"all") println(str)

  c0=0;
  c=rand(5);
  dmax=1;
  nmax=3;
  (idx,d)=neighbours(c0,c,dmax,nmax);
  display([idx d]);

  c0=[0 0];
  c=rand(5,2);
  dmax=1;
  nmax=3;
  (idx,d)=neighbours(c0,c,dmax,nmax);
  display([idx d]);

  (ds,dt)=coord2dist(c0,c;st=true);
  println(size(ds));
  display(ds);
  display(dt);
  display(ds+dt);
  (idx,d)=neighbours(c0,c,dmax,nmax;st=true,sc=1);
  display([idx d]);

end

str=("--------- Test for grid2D -----------")

if isequal(funcname,"grid2D") || isequal(funcname,"all") println(str)

  c1=1:3;
  c2=1:5;
  (c,X,Y)=grid2D(c1,c2);
  display(c);

end

str=("--------- Test for invdist -----------")

if isequal(funcname,"invdist") || isequal(funcname,"all") println(str)

  ck=0;
  c=[1;2;3];
  z=[0;1;0];
  pow=0;dmax=100;nmax=100;
  zk=invdist(ck,c,z,dmax,nmax,pow);
  display(zk);

  ck=[0;1];
  c=[1;1;2];
  z=[0;1;0];
  pow=2;dmax=100;nmax=100;
  zk=invdist(ck,c,z,dmax,nmax,pow);
  display(zk);

  ck=[0 0];
  c=[[0 1];[1 1];[2 1]];
  z=[0;1;0];
  pow=2;dmax=100;nmax=100;
  zk=invdist(ck,c,z,dmax,nmax,pow);
  display(zk);

  ck=collect(0:0.1:2);
  c=[0;1;2];
  z=[0;1;0];
  pow=2;dmax=100;nmax=100;
  zk=invdist(ck,c,z,dmax,nmax,pow);
  display(zk);

  ck=[0 0];
  c=[[0 1];[1 1];[2 1]];
  z=[0;1;0];
  pow=2;dmax=100;nmax=100;
  zk=invdist(ck,c,z,dmax,nmax,pow;st=true,sc=1);
  display(zk);

end

str=("--------- Test for gausspdf -----------")

if isequal(funcname,"gausspdf") || isequal(funcname,"all") println(str)

  z=0;
  f=gausspdf(z);
  display([f z]);

  z=(-3:1:3);
  f=gausspdf.(z);
  display(f);

  z=(-3:1:3);
  f=gausspdf.(z;m=1,v=1);
  display(f);

end

str=("--------- Test for gausscdf -----------")

if isequal(funcname,"gausspdf") || isequal(funcname,"all") println(str)

  z=0;
  p=gausscdf(z);
  display(p);

  z=-4:1:4;
  p=gausscdf.(z);
  display(p);

  z=-4:1:4;
  p=gausscdf.(z,m=1,v=0);
  display(p);

end

str=("--------- Test for gaussinv -----------")

if isequal(funcname,"gaussinv") || isequal(funcname,"all") println(str)

  p=0.5;
  z=gaussinv(p);
  display(z);

  p=0.1:0.2:0.9;
  z=gaussinv.(p);
  display(z);

end;

str=("--------- Test for interp1D -----------")

if isequal(funcname,"interp1D") || isequal(funcname,"all") println(str)

  x=collect(1:1:5);
  T=[x x.^2];
  a=2;
  yint=interp1D(a,T);
  display(yint);

  xint=collect(1.5:1:4.5);
  yint=interp1D(xint,T);
  display(yint);

  xint=[1.5 3.5;2.5 4.5];
  yint=interp1D(xint,T);
  display(yint);

end

str=("--------- Test for trapezint -----------")

if isequal(funcname,"trapezint") || isequal(funcname,"all") println(str)

  f=z->gausspdf.(z);
  A=trapezint(f,0,0);println(A);
  A=trapezint(f,-5,0);println(A);
  A=trapezint(f,-5,0;n=10);println(A);

  z=collect(-5:1:0);
  f=[z gausspdf.(z)];
  A=trapezint(f,-5,0);println(A);

end

str=("--------- Test for kernelsmoothing -----------")

if isequal(funcname,"kernelsmoothing") || isequal(funcname,"all") println(str)

  c=collect(0.1:0.1:1);z=rand(10);
  ck=collect(0:0.01:1);
  dmax=100;nmax=100;s=0.1;
  zk=kernelsmoothing(ck,c,z,dmax,nmax,s);println(zk);
  h=plot(ck,zk)
  scatter!(h,c,z,markersize=10)
  display(h)

  c=[collect(0:0.1:1) rand(11)];z=rand(11);
  dmax=100;nmax=100;s=0.1;
  ck=[collect(0:0.1:1) 0.5*ones(11,1)];
  zk=kernelsmoothing(ck,c,z,dmax,nmax,s);println(zk);
  h=scatter(c[:,1],c[:,2],markersize=10*z)
  scatter!(h,ck[:,1],ck[:,2],markersize=10*zk,markercolor=:green)
  display(h)

  c=[collect(0:0.1:1) rand(11)];z=rand(11);
  dmax=100;nmax=100;s=0.1;
  ck=[collect(0:0.1:1) 0.5*ones(11)];
  zk=kernelsmoothing(ck,c,z,dmax,nmax,s;st=true,sc=1);println(zk);
  h=scatter(c[:,1],c[:,2],markersize=10*z)
  scatter!(h,ck[:,1],ck[:,2],markersize=10*zk,markercolor=:green)
  display(h)

end

str=("--------- Test for decluster -----------")

if isequal(funcname,"decluster") || isequal(funcname,"all") println(str)

  c=rand(10);
  w=decluster(c,5);println(w);
  #scatter(c,zeros(50,1),markersize=200*w)

  c=rand(10,2);
  w=decluster(c,5);println(w);
  #scatter(c[:,1],c[:,2],markersize=200*w)

  c=rand(10,2);
  w=decluster(c,5;st=true,sc=1);println(w);
  #scatter(c[:,1],c[:,2],markersize=200*w)

end

str=("--------- Test for bowleygalton -----------")

if isequal(funcname,"bowleygalton") || isequal(funcname,"all") println(str)

  z=randn(1000);
  sk=bowleygalton(z);
  println(sk);

end

str=("--------- Test for yeojohnson -----------")

if isequal(funcname,"yeojohnson") || isequal(funcname,"all") println(str)

  z=exp.(randn(1000));
  zyeo=yeojohnson(z,-1);
  p1=histogram(z);display(p1);
  p2=histogram(zyeo);display(p2);

end

str=("--------- Test for yeojohnsoninv -----------")

if isequal(funcname,"yeojohnsoninv") || isequal(funcname,"all") println(str)

  z=exp.(randn(10));
  zyeo=yeojohnson(z,-1);
  zz=yeojohnsoninv(zyeo,-1);
  display([z zz]);

end

str=("--------- Test for funcmin -----------")

if isequal(funcname,"funcmin") || isequal(funcname,"all") println(str)

  x0=funcmin(x->(x-0.5)^2,-1,1);
  println(x0);

  k=0.5; f=(x,k)->(x-k)^2;
  x0=funcmin(f,-1,1,k);
  println(x0);

  k=2; f=(x;k)->(x-0.5)^k;
  x0=funcmin(f,-1,1;k);
  println(x0);

end

str=("--------- Test for funcsolve -----------")

if isequal(funcname,"funcsolve") || isequal(funcname,"all") println(str)

  x0=funcsolve(x->2*x+1,-1,1);
  println(x0);

  k=2; f=(x,k)->k*x+1;
  x0=funcsolve(f,-1,1,k);
  println(x0);

  k=1; f=(x;k)->2*x+k;
  x0=funcsolve(f,-1,1;k);
  println(x0);

end

str=("--------- Test for designmatrix -----------")

if isequal(funcname,"designmatrix") || isequal(funcname,"all") println(str)

  n=5;
  x=rand(n); y=rand(n); z=rand(n);

  c=x; deg=2;
  X=designmatrix(c,deg);
  XX=[ones(n,1) x x.^2];
  display(XX-X);

  c=[x y z]; deg=[1 0 0 ; 0 1 0 ; 0 0 1];
  X=designmatrix(c,deg);
  XX=[ones(n,1) x y z];
  display(XX-X);

  c=[x y]; deg=[1 0 ; 1 1];
  X=designmatrix(c,deg);
  XX=[ones(n,1) x x.*y y];
  display(XX-X);

  c=[x y]; deg=[2 0 ; 1 2];
  X=designmatrix(c,deg);
  XX=[ones(n,1) x x.^2 x.*y y y.^2];
  display(XX-X);

  c=[x y]; deg=[2 0 ; 1 2];
  X=designmatrix(c,deg);
  XX=[ones(n,1) x x.^2 x.*y y y.^2];
  display(XX-X);

  c=[x y]; deg=[0 0 ; 0 0];
  X=designmatrix(c,deg);
  XX=ones(n,1);
  display(XX-X);

end

str=("--------- Test for leastsquares -----------")

if isequal(funcname,"leastsquares") || isequal(funcname,"all") println(str)

  n=50;
  x=rand(n); y=rand(n);
  w=rand(n); w=w/sum(w);

  c=[x y]; 
  z= 2 .+ x .+ 3*y + randn(n,1)/100; 
  z=vec(z);
  deg=[1 0 ;0 1]; 
  X=designmatrix(c,deg);
  (b,Vb,s2)=leastsquares(X,z);
  display([[2;1;3] b]);

  c=[x y]; 
  z=2 .+ x .+ y .+ 3*x.*y + randn(n,1)/100; 
  z=vec(z);
  deg=[1 0 ;1 1];
  X=designmatrix(c,deg);
  (b,Vb,s2)=leastsquares(X,z);
  display([[2;1;3;1] b]);

  (b,Vb,s2)=leastsquares(X,z;w);
  display([[2;1;3;1] b]);

end

str=("--------- Test for localregression -----------")

if isequal(funcname,"localregression") || isequal(funcname,"all") println(str)

  ck=collect(0:0.01:1);
  c=rand(10);z=rand(10);
  dmax=Inf;nmax=Inf;
  s=0.1;
  deg=0;
  (zk,vk)=localregression(ck,c,z,dmax,nmax,s,deg);
  display([ck zk]);
  h=scatter(c,z);
  plot!(h,ck,zk);
  display(h);

  deg=1;
  (zk,vk)=localregression(ck,c,z,dmax,nmax,s,deg);
  plot!(h,ck,zk);
    display(h);

  deg=2;
  (zk,vk)=localregression(ck,c,z,dmax,nmax,s,deg);
  plot!(h,ck,zk);
  display(h);

  c=[collect(0:0.1:1) rand(11)];z=rand(11);
  dmax=100;nmax=100;
  s=0.1;
  deg=[0 0;0 0];
  ck=[collect(0:0.1:1) 0.5*ones(11,1)];
  zk1=kernelsmoothing(ck,c,z,dmax,nmax,s);
  h=scatter(c[:,1],c[:,2],markersize=10*z);
  scatter!(h,ck[:,1],ck[:,2],markersize=10*zk,markercolor=:green);
  (zk2,vk2)=localregression(ck,c,z,dmax,nmax,s,deg);
  display([zk1 zk2]);

end

str=("--------- Test for gwregression -----------")

if isequal(funcname,"gwregression") || isequal(funcname,"all") println(str)

  ck=collect(0:0.1:1);
  nk=size(ck,1);
  c=collect(0:0.1:1);
  y1=c+randn(11)/10;
  y2=c+randn(11)/10;
  z=y1+y2+randn(11)/10;
  Y=[y1 y2];
  yk1=Vector{Float64}(undef,11);
  yk2=Vector{Float64}(undef,11);
  for i in 1:11 yk1[i]=interp1D(ck[i],[c y1]) end;
  for i in 1:11 yk2[i]=interp1D(ck[i],[c y2]) end;
  Yk=[yk1 yk2];
  dmax=Inf;nmax=Inf;
  s=0.1;
  deg=[1 0;0 1];
  (zk,vk)=gwregression(ck,c,z,Yk,Y,dmax,nmax,s,deg);
  display([yk1+yk2 zk]);
  h=scatter(c,z);
  plot!(h,ck,zk);
  display(h);

end

str=("--------- Test for kerneldensity -----------")

if isequal(funcname,"kerneldensity") || isequal(funcname,"all") println(str)

  n=1000;
  s=0.2;
  nk=100;
  k=6;
  tol=1e-6;
  w=ones(n);

  nn=false;
  z=randn(n);
  (zk,fk0)=kerneldensity(z,s);
  (zk,fk1)=kerneldensity(z,s;nn,nk,k,tol);
  (zk,fk2)=kerneldensity(z,s;nn,w,nk,k,tol);
  p1=plot(zk,fk0);
  plot!(p1,zk,fk1);
  plot!(p1,zk,fk2);
  plot!(p1,zk,gausspdf.(zk;m=0,v=1));
  display(p1);
  dk=diff(zk);dk=dk[1];
  A=0.5*dk*sum((fk0[1:end-1]+fk0[2:end]));println(A);
  A=0.5*dk*sum((fk1[1:end-1]+fk1[2:end]));println(A);
  A=0.5*dk*sum((fk2[1:end-1]+fk2[2:end]));println(A);

  nn=true;
  z=exp.(randn(n));
  (zk,fk0)=kerneldensity(z,s;nn);
  (zk,fk1)=kerneldensity(z,s;nn,w,nk,k,tol);
  (zk,fk2)=kerneldensity(z,s;nn,w,nk,k,tol);
  p2=plot(zk,fk0);
  plot!(p2,zk,fk1);
  plot!(p2,zk,fk2);
  plot!(p1,zk,gausspdf.(zk;m=0,v=1));
  display(p2);
  dk=diff(zk);dk=dk[1];
  A=0.5*dk*sum((fk0[1:end-1]+fk0[2:end]));println(A);
  A=0.5*dk*sum((fk1[1:end-1]+fk1[2:end]));println(A);
  A=0.5*dk*sum((fk2[1:end-1]+fk2[2:end]));println(A);

end

str=("--------- Test for pdf2cdf -----------")

if isequal(funcname,"pdf2cdf") || isequal(funcname,"all") println(str)

  z=randn(1000)
  (zk,fk)=kerneldensity(z,0.2)
  Fk=pdf2cdf(zk,fk)
  display([zk,Fk])
  # p1=plot(zk,fk)
  # plot!(p1,zk,Fk)
  # plot!(p1,zk,gausspdf.(zk))
  # plot!(p1,zk,gausscdf.(zk))
  # display(p1)

  z=exp.(randn(1000))
  (zk,fk)=kerneldensity(z,0.6)
  Fk=pdf2cdf(zk,fk)
  display([zk,Fk])
  # p2=plot(zk,fk)
  # plot!(p2,zk,Fk)
  # plot!(p2,zk,gausspdf.(zk))
  # plot!(p2,zk,gausscdf.(zk))
  # display(p2)

end

str=("--------- Test for cdfinv -----------")

if isequal(funcname,"cdfinv") || isequal(funcname,"all") println(str)

  (z,f)=kerneldensity(randn(100),0.4)
  F=pdf2cdf(z,f)

  p=0.5
  q=cdfinv(p,z,F)
  display([typeof(p),typeof(q)])
  display([q p])

  p=F
  q=cdfinv(p,z,F)
  display([typeof(p),typeof(q)])
  display([z q])

  P=rand(5,3)
  Q=cdfinv(P,z,F)
  display([typeof(P),typeof(Q)])
  display(P);display(Q)

  p=rand(1000)
  zsim=cdfinv(p,z,F)
  # histogram(zsim)

end

str=("--------- Test for qqgauss -----------")

if isequal(funcname,"qqgauss") || isequal(funcname,"all") println(str)

  y=rand(10)
  z=qqgauss(y)
  println((y,z))
  # p1=histogram(z)
  # display(p1)

  # y=randn(1000)
  # y=sort(y);
  # plot(qqgauss(y),y)

end

str=("--------- Test for qqgaussplot -----------")

if isequal(funcname,"qqgaussplot") || isequal(funcname,"all") println(str)

  y=randn(100)*2 .+ 1; 
  h=qqgaussplot(y);
  display(h);

end

str=("--------- Test for gaussmultpdf -----------")

if isequal(funcname,"gaussmultpdf") || isequal(funcname,"all") println(str)

  f=gaussmultpdf([0 0]);display(f);
  f=gaussmultpdf([0 0; 0 0]);display(f);
  f=gaussmultpdf([0 0; 0 0;0 0]);display(f);

end

str=("--------- Test for randgaussmult -----------")

if isequal(funcname,"randgaussmult") || isequal(funcname,"all") println(str)

  n=1024;

  display("Using pseudo-random numbers");

  m=[0;0];
  V=[1 0;0 1];
  z=randgaussmult(n,2);     
  mest=[mean(z[:,1]),mean(z[:,2])];
  Vest= [std(z[:,1])         cor(z[:,1],z[:,2]);
         cor(z[:,1],z[:,2])  std(z[:,2])]
  print("[m mest] = ");display([m mest]);
  print("[V Vest] = ");display([V Vest]);
  println();

  m=[2;-1]
  V=diagm([1;1])
  z=randgaussmult(n,2;m,V);
  mest=[mean(z[:,1]),mean(z[:,2])];
  Vest= [std(z[:,1])         cor(z[:,1],z[:,2]);
         cor(z[:,1],z[:,2])  std(z[:,2])]
  print("[m mest] = ");display([m mest]);
  print("[V Vest] = ");display([V Vest]);
  println();

  m=[0;0]
  V=[1 -0.9;-0.9 1]
  z=randgaussmult(n,2;m,V);
  mest=[mean(z[:,1]),mean(z[:,2])];
  Vest= [std(z[:,1])         cor(z[:,1],z[:,2]);
         cor(z[:,1],z[:,2])  std(z[:,2])]
  print("[m mest] = ");display([m mest]);
  print("[V Vest] = ");display([V Vest]);
  println();

  h=scatter(z[:,1],z[:,2];xlims=[-3,3],ylims=[-3,3]); 
  display(h);


  display("Using quasi-random numbers");

  m=[0;0];
  V=[1 0;0 1];
  z=randgaussmult(n,2;algo="quasi");     
  mest=[mean(z[:,1]),mean(z[:,2])];
  Vest= [std(z[:,1])         cor(z[:,1],z[:,2]);
         cor(z[:,1],z[:,2])  std(z[:,2])]
  print("[m mest] = ");display([m mest]);
  print("[V Vest] = ");display([V Vest]);
  println();

  m=[2;-1]
  V=diagm([1;1])
  z=randgaussmult(n,2;m,V,algo="quasi");
  mest=[mean(z[:,1]),mean(z[:,2])];
  Vest= [std(z[:,1])         cor(z[:,1],z[:,2]);
         cor(z[:,1],z[:,2])  std(z[:,2])]
  print("[m mest] = ");display([m mest]);
  print("[V Vest] = ");display([V Vest]);
  println();

  m=[0;0]
  V=[1 -0.9;-0.9 1]
  z=randgaussmult(n,2;m,V,algo="quasi");
  mest=[mean(z[:,1]),mean(z[:,2])];
  Vest= [std(z[:,1])         cor(z[:,1],z[:,2]);
         cor(z[:,1],z[:,2])  std(z[:,2])]
  print("[m mest] = ");display([m mest]);
  print("[V Vest] = ");display([V Vest]);
  println();

  h=scatter(z[:,1],z[:,2];xlims=[-3,3],ylims=[-3,3]); 
  display(h);

end

str=("--------- Test for gaussmulprob_MC -----------")

if isequal(funcname,"gaussmultprob_MC") || isequal(funcname,"all") println(str)

  n=Int(1e6);
  m=[0;0];
  V=[1 0 ; 0 1];
  lb=[-Inf,-Inf];
  ub=[1;2];
  ndim=2;
  z=randgaussmult(n,ndim;m,V);
  idx=(z[:,1].<ub[1]) .&& (z[:,2].<ub[2]);
  p1=sum(idx)/n;
  p2=gaussmultprob_MC(lb,ub;m,V,n);
  println("p1,p2=",(p1,p2));
  println();

  ndim=5;
  n=Int(1e6);
  m=zeros(ndim);
  V=diagm(ones(ndim));
  lb=-Inf*ones(ndim);
  ub=zeros(ndim);
  p=gaussmultprob_MC(lb,ub;m,V,n);
  println("ptheor=$(0.5^ndim), p=$p");
  println();
  
  ndim=5;
  lb=-Inf*ones(ndim);
  ub=zeros(ndim);
  p=gaussmultprob_MC(lb,ub;verb=true);
  println("ptheor=$(0.5^ndim), p=$p");
  println();

  ndim=1;
  lb=-Inf*ones(ndim);
  ub=zeros(ndim);
  p=gaussmultprob_MC(lb,ub;verb=true);
  println("ptheor=$(0.5), p=$p");

end

str=("--------- Test for funcmultmin -----------")

  if isequal(funcname,"funcmultmin") || isequal(funcname,"all") println(str)

  xi=[1.6;1.6];
  function f1(x) out=(x[1]-1)^2+(x[2]+1)^2; return out; end;
  r=1;
  tol=1e-6;
  nit=100;
  x0=funcmultmin(f1,xi;r,tol,nit,algo="neldermead");
  println(x0)
  x0=funcmultmin(f1,xi;r,tol,nit,algo="factorialstar");
  println(x0)

  k=2;
  function f2(x,k) out=(x[1]-1)^k+(x[2]+1)^k; return out; end;
  x0=funcmultmin(f2,xi,k,algo="neldermead");
  println(x0);
  x0=funcmultmin(f2,xi,k,algo="factorialstar");
  println(x0);

  k=2;
  function f3(x;k) out=(x[1]-1)^k+(x[2]+1)^k; return out; end;
  x0=funcmultmin(f3,xi;k,algo="neldermead");
  println(x0);
  x0=funcmultmin(f3,xi;k,algo="factorialstar");
  println(x0);

  x0=funcmultmin(f3,xi;k,verb=true,algo="neldermead");
  x0=funcmultmin(f3,xi;k,verb=true,algo="factorialstar");

end

str=("--------- Test for model -----------")

if isequal(funcname,"model") || isequal(funcname,"all") println(str)

  # Test optional syntax for a single model

  d=[0,1];

  v1=model(d,"nugV",1);
  v2=model(d,["nugV"],[1]);
  display([v1 v2])

  v1=model(d,"expoV",[1,1]);
  v2=model(d,["expoV"],[[1,1]]);
  display([v1 v2])

  # Test mode individually

  d=0:0.1:2;

  v=model(d,"nugV",1);
  p1=plot(d,v;xlimits=(0,2),ylimits=(0,max(v...)));
  display(p1);

  c=model(d,"nugC",1);
  p1=plot(d,c;xlimits=(0,2),ylimits=(0,max(v...)));
  display(p1);

  v=model(d,"expoV",[1,1]);
  p1=plot(d,v;xlimits=(0,2),ylimits=(0,max(v...)));
  display(p1);

  c=model(d,"expoC",[1,1]);
  p1=plot(d,c;xlimits=(0,2),ylimits=(0,max(v...)));
  display(p1);

  v=model(d,"gaussV",[1,1]);
  p1=plot(d,v;xlimits=(0,2),ylimits=(0,max(v...)));
  display(p1);

  c=model(d,"gaussC",[1,1]);
  p1=plot(d,c;xlimits=(0,2),ylimits=(0,max(v...)));
  display(p1);

  v=model(d,"spherV",[1,1]);
  p1=plot(d,v;xlimits=(0,2),ylimits=(0,max(v...)));
  display(p1);

  c=model(d,"spherC",[1,1]);
  p1=plot(d,c;xlimits=(0,2),ylimits=(0,max(v...)));
  display(p1);

  v=model(d,"hsinV",[1,0.5]);
  p1=plot(d,v;xlimits=(0,2),ylimits=(0,max(v...)));
  display(p1);

  c=model(d,"hsinC",[1,0.5]);
  p1=plot(d,c;xlimits=(0,2),ylimits=(0,max(v...)));
  display(p1);

  c=model(d,"cauchyC",[1,0.5]);
  p1=plot(d,c;xlimits=(0,2),ylimits=(0,max(v...)));
  display(p1);

  v=model(d,"cauchyV",[1,0.5]);
  p1=plot(d,v;xlimits=(0,2),ylimits=(0,max(v...)));
  display(p1);

  c=model(d,"ratquaC",[1,0.5,1]);
  p1=plot(d,c;xlimits=(0,2),ylimits=(0,max(v...)));
  display(p1);

  v=model(d,"ratquaV",[1,0.5,1]);
  p1=plot(d,v;xlimits=(0,2),ylimits=(0,max(v...)));
  display(p1);

  c=model(d,"maternC",[1,0.5,0.5]);
  p1=plot(d,c;xlimits=(0,2),ylimits=(0,1.2*max(v...)));
  display(p1);

  c=model(d,"maternC",[1,0.5,100]);
  p1=plot(d,c;xlimits=(0,2),ylimits=(0,1.2*max(v...)));
  display(p1);

  v=model(d,"maternV",[1,0.5,0.5]);
  p1=plot(d,v;xlimits=(0,2),ylimits=(0,1.2*max(v...)));
  display(p1);

  v=model(d,"maternV",[1,0.5,100]);
  p1=plot(d,v;xlimits=(0,2),ylimits=(0,1.2*max(v...)));
  display(p1);

  v=model(d,"linV",1);
  p1=plot(d,v;xlimits=(0,2),ylimits=(0,max(v...)));
  display(p1);

  v=model(d,"powV",[1,0.5]);
  p1=plot(d,v;xlimits=(0,2),ylimits=(0,max(v...)));
  display(p1);

  v=model(d,["nugV","expoV"],[1,[1,1]]);
  p1=plot(d,v;xlimits=(0,2),ylimits=(0,max(v...)));
  display(p1);

  d=[1 0;0.25 2];
  modelname=["nugV","expoV"];
  modelparam=[0.5,[2,3]];
  v=model(d,modelname,modelparam);
  println("vtot=",v);

  d=rand(5,5);
  modelname=["nugV","expoV"];
  modelparam=[0.5,[2,3]];
  v=model(d,modelname,modelparam);
  println("vtot=",v);

  d=rand(5);

  modelname=["nugV","maternV"];
  modelparam1=[0.5,[2,3,1]];
  modelparam2=[0.5,2,3,1];
  v1=model(d,modelname,modelparam1);
  v2=model(d,modelname,modelparam2;parvec=true);
  v3=model(d,modelname,modelparam1;parvec=true);
  println("vtot=");
  display([v1 v2 v3]);

end

str=("--------- Test for pairsindex -----------")

if isequal(funcname,"pairsindex") || isequal(funcname,"all") println(str)

  (idx1,idx2)=pairsindex(4);
  display([idx1,idx2]);

  (idx1,idx2)=pairsindex(4,4);
  display([idx1,idx2]);

  (idx1,idx2)=pairsindex(4,3);
  display([idx1,idx2]);

end

str=("--------- Test for pairsplot -----------")

if isequal(funcname,"pairsplot") || isequal(funcname,"all") println(str)

  n=50;
  c=rand(n,2);
  dmin=0;
  dmax=0.2;
  (idx1,idx2,h)=pairsplot(c,dmin,dmax);
  display(h);
  display([idx1 idx2]);

  dmin=0;
  dmax=Inf;
  amin=70;
  amax=-70;
  (idx1,idx2,h)=pairsplot(c,dmin,dmax;amin,amax);
  display(h);
  display([idx1 idx2]);

end

str=("--------- Test for variogram1D -----------")

if isequal(funcname,"variogram1D") || isequal(funcname,"all") println(str)

  n=1000;
  z=Vector{Float64}(undef,n);
  a=0.7;
  z[1]=randn(1)[1];
  for i in 2:n
    z[i]=a*z[i-1]+randn(1)[1];
  end
  nc=50;
  (va,h)=variogram1D(z,nc,disp=true);
  println(va);

end

str=("--------- Test for covariogram1D -----------")

if isequal(funcname,"covariogram1D") || isequal(funcname,"all") println(str)

  n=1000;
  z=Vector{Float64}(undef,n);
  a=0.7;
  z[1]=randn(1)[1];
  for i in 2:n
    z[i]=a*z[i-1]+randn(1)[1];
  end
  nc=50;
  (co,h)=covariogram1D(z,nc;disp=true);
  display(co);

end

str=("--------- Test for crossvariogram1D -----------")

if isequal(funcname,"crossvariogram1D") || isequal(funcname,"all") println(str)

  n=1000;
  z=Vector{Float64}(undef,n);
  a=0.7;
  z[1]=randn(1)[1];
  for i in 2:n
    z[i]=a*z[i-1]+randn(1)[1];
  end
  z1=z;
  z2=-z;
  nc=50;
  (va,h)=crossvariogram1D(z1,z2,nc;disp=true);
  println(va);

end

str=("--------- Test for crosscovariogram1D -----------")

if isequal(funcname,"crosscovariogram1D") || isequal(funcname,"all") println(str)

  n=1000;
  z=Vector{Float64}(undef,n);
  a=0.7;
  z[1]=randn(1)[1];
  for i in 2:n
    z[i]=a*z[i-1]+randn(1)[1];
  end
  z1=z[1:end-2];
  z2=z[3:end];
  nc=25;
  (co,h)=crosscovariogram1D(z1,z2,nc;disp=true);
  println(co);

end

str=("--------- Test for variogram -----------")

if isequal(funcname,"variogram") || isequal(funcname,"all") println(str)

  n=100;
  c=rand(n,2);
  z=randn(n);
  cl=collect(0:0.1:1);
  (d,va,o,h)=variogram(c,z,cl;disp=true);
  display([d va o])

end

str=("--------- Test for covariogram -----------")

if isequal(funcname,"covariogram") || isequal(funcname,"all") println(str)

  n=100;
  c=rand(n,2);
  z=randn(n);
  cl=0:0.1:1;
  (d,co,o,h)=covariogram(c,z,cl;disp=true);
  display([d co o])

end

str=("--------- Test for crossvariogram -----------")

if isequal(funcname,"crossvariogram") || isequal(funcname,"all") println(str)

  n=100;
  c=rand(n,2);
  z=randn(n);
  z1=z;
  z2=-z;
  cl=0:0.1:1;
  (d,va,o)=crossvariogram(c,z1,z2,cl;disp=true);
  display([d va o])

end

str=("--------- Test for crosscovariogram -----------")

if isequal(funcname,"crosscovariogram") || isequal(funcname,"all") println(str)

  n=100;
  c=rand(n,2);
  z=randn(n);
  c1=c;
  c2=c;
  z1=z;
  z2=-z;
  cl=0:0.1:1;
  (d,co,o,h)=crosscovariogram(c1,c2,z1,z2,cl;disp=true);
  display([d co o])

end

str=("--------- Test all (cross)(co)variogram for 1D case")

if isequal(funcname,"variogram1D") ||
  isequal(funcname,"covariogram1D") || 
  isequal(funcname,"crossvariogram1D") || 
  isequal(funcname,"crosscovariogram1D") || 
  isequal(funcname,"all") println(str)

  n=100;
  c=collect(1:n);
  z=randn(n);
  c1=c;
  c2=c;
  z1=z;
  z2=z;
  cl=0:1:20;
  nc=length(cl)-1;

  (d,va,o,h)=variogram(c,z,cl;disp=true);
  (va,h)=variogram1D(z,nc;disp=true);
  println(o)

  (d,co,o,h)=covariogram(c,z,cl;disp=true);
  (va,h)=covariogram1D(z,nc;disp=true);
  println(o)

  (d,va,o,h)=crossvariogram(c,z1,z2,cl;disp=true);
  (va,h)=crossvariogram1D(z1,z2,nc;disp=true);
  println(o)

  (d,co,o,h)=crosscovariogram(c1,c2,z1,z2,cl;disp=true);
  (co,h)=crosscovariogram1D(z1,z2,nc;disp=true);
  println(o)

end

str=("--------- Test for modelfit : simple cases")

if isequal(funcname,"modelfit") || isequal(funcname,"all") println(str)

  n=5;
  d=collect(0:1/(n-1):1);
  d=d.+0.1;
  o=ones(n);

  modname=["nugV","spherV"];
  modpar=[1,[1,1]];
  modpari=[0.8,[0.8,1.1]];
  va=model(d,modname,modpar);
  modpar0=modelfit(d,va,o,modname,modpari);
  display(modpar)
  display(modpar0)

  modname="spherV";
  modpar=[1,1];
  modpari=[0.8,1.1];
  va=model(d,modname,modpar);
  modpar0=modelfit(d,va,o,modname,modpari);
  display(modpar)
  display(modpar0)

  modname="spherC";
  modpar=[1,1];
  modpari=[0.8,1.1];
  co=model(d,modname,modpar);
  modpar0=modelfit(d,co,o,modname,modpari);
  display(modpar)
  display(modpar0)

end

str=("--------- Test for modelfit : real case")

if isequal(funcname,"modelfit") || isequal(funcname,"all") println(str)

  modnameC=["nugC","spherC"];
  modnameV=["nugV","spherV"];
  modpar=[0.5,[1,0.5]];
  modpari=[0.5,[0.8,0.6]];
  c=rand(200,2);
  z=simuchol(c,modnameC,modpar);
  cl=0:0.05:0.8;

  (d,va,o,h1)=variogram(c,z,cl;disp=true);
  (modpar0,_)=modelfit(d,va,o,modnameV,modpari;h=h1);
  display(modpar0)

  (d,co,o,h2)=covariogram(c,z,cl;disp=true);
  (modpar0,_)=modelfit(d,co,o,modnameC,modpari;h=h2);
  display(modpar0)

end

str=("--------- Test for coord2K")

if isequal(funcname,"coord2K") || isequal(funcname,"all") println(str)

  # Spatial model - abridged syntax

  c1=[0;1;2];c2=c1;
  modname="expoV";
  modpar=[1,2];
  K1=coord2K(c1,c2,modname,modpar)
  modname=["expoV"];
  modpar=[[1,2]];
  K2=coord2K(c1,c2,modname,modpar)
  display([K1 K2])

  # Spatial model - nested multivariate case

  c1=[0;1;2];c2=c1;
  modname=["nugV","expoV"];
  modpar=[1,[1,2]];
  idx1=[1,1,1];
  idx2=[2,2,2];
  A=[[1 0.01;0.01 1],[1.0 0.9;0.9 1.0]];
  display(A);

  K1=coord2K(c1,c2,modname,modpar;idx1,idx2,A);
  D=coord2dist(c1,c2);
  K2=model(D,modname,modpar);
  display(K1);
  display(K2);

  # Space-time model - univariate cases

  x=collect(0:0.02:1.2);   # spatial 1D coordinate
  t=collect(0:0.02:1);     # time coordinate
  (c,_,_)=grid2D(x,t);
  c0=[0 0];
  nx=length(x); nt=length(t);

  modname="gaussCST";
  modpar=[1,1,1];
  K=coord2K(c0,c,modname,modpar;st=true);
  K=reshape(K,nt,nx);
  h=heatmap(x,t,K;xlabel="dx",ylabel="dt");
  display(h);

  modname=["nugC/nugC","/spherC"];
  modpar=[[1],[1,1]];
  K=coord2K(c0,c,modname,modpar;st=true);
  K=reshape(K,nt,nx);
  h=heatmap(x,t,K;xlabel="dx",ylabel="dt");
  display(h);

  # Space-time model - multivariate case

  x=collect(0:0.02:1.2);   # spatial 1D coordinate
  t=collect(0:0.02:1);     # time coordinate
  (c,_,_)=grid2D(x,t);
  c0=[0 0];
  nx=length(x); nt=length(t);
  n=size(c,1);

  modname="gaussCST";
  modpar=[1,1,1];
  A=[2 0.8;0.8 1];
  display(A);

  idx0=1;
  idx=Int.(ones(n));
  K=coord2K(c0,c,modname,modpar;idx1=idx0,idx2=idx,A,st=true);
  K=reshape(K,nt,nx);
  h=heatmap(x,t,K;xlabel="dx",ylabel="dt");
  display(h);

  idx0=2;
  idx=Int.(2*ones(n));
  K=coord2K(c0,c,modname,modpar;idx1=idx0,idx2=idx,A,st=true);
  K=reshape(K,nt,nx);
  h=heatmap(x,t,K;xlabel="dx",ylabel="dt");
  display(h);

  idx0=1;
  idx=Int.(2*ones(n));
  K=coord2K(c0,c,modname,modpar;idx1=idx0,idx2=idx,A,st=true);
  K=reshape(K,nt,nx);
  h=heatmap(x,t,K;xlabel="dx",ylabel="dt");
  display(h);

end

str=("--------- Test for variogramCI")

if isequal(funcname,"variogramCI") || isequal(funcname,"all") println(str)

  c=rand(100,2);
  modname="expoC";modpar=[1 0.5];
  z=simuchol(c,modname,modpar);
  cl=collect(0:0.05:1);
  nsim=200;conflev=0.95;
  disp=true;
  (d,va,o,lb,ub,h)=variogramCI(c,z,cl;disp);
  display([lb ub]);

end

str=("--------- Test for covariogramCI")

if isequal(funcname,"covariogramCI") || isequal(funcname,"all") println(str)

  c=rand(100,2);
  modname="expoC";modpar=[1 0.5];
  z=simuchol(c,modname,modpar);
  cl=-0:0.05:1;
  nsim=200;conflev=0.95;
  disp=true;
  (d,co,o,lb,ub,h)=covariogramCI(c,z,cl;disp);
  display([lb ub]);

end

str=("--------- Test for iso2aniso 2D -----------")

if isequal(funcname,"iso2aniso") || isequal(funcname,"all") println(str)

  ang=collect(-pi:pi/16:pi)
  n=length(ang)
  x=cos.(ang);y=sin.(ang)
  ci=[x y]
  # h=scatter(ci[:,1],ci[:,2],markercolor=:blue)
  # scatter!(h,[ci[17,1]],[ci[17,2]],markercolor=:red)
  # scatter!(h,aspect_ratio=1)

  a=22.5
  r=2
  ca=iso2aniso(ci,a,r)
  # h=scatter(ca[:,1],ca[:,2],markercolor=:blue)
  # scatter!(h,[ca[17,1]],[ca[17,2]],markercolor=:red)
  # scatter!(h,aspect_ratio=1)

  cii=aniso2iso(ca,a,r)
  # h=scatter(cii[:,1],cii[:,2],markercolor=:blue)
  # scatter!(h,[cii[17,1]],[cii[17,2]],markercolor=:red)
  # scatter!(h,aspect_ratio=1)

  display(ci)
  display(cii)

end

str=("--------- Test for iso2aniso 3D -----------")

if isequal(funcname,"iso2aniso") || isequal(funcname,"all") println(str)

  ang=collect(-pi:pi/16:pi)
  n=length(ang)
  x=cos.(ang);y=sin.(ang)
  ci=[x y ones(n)*1]

  a=[0 0]
  r=[1 1]

  # h=scatter(ci[:,1],ci[:,2],ci[:,3],markercolor=:blue)
  # scatter!(h,[ci[17,1]],[ci[17,2]],[ci[17,3]],markercolor=:red)
  # scatter!(h,aspect_ratio=1)

  ca=iso2aniso(ci,a,r)

  # h=scatter(ca[:,1],ca[:,2],ca[:,3],markercolor=:blue)
  # scatter!(h,[ca[17,1]],[ca[17,2]],[ca[17,3]],markercolor=:red)
  # scatter!(h,aspect_ratio=1)

  cii=aniso2iso(ca,a,r)
  cii=round.(cii*1e6)/1e6

  # h=scatter(cii[:,1],cii[:,2],cii[:,3],markercolor=:blue)
  # scatter!(h,[cii[17,1]],[cii[17,2]],[cii[17,3]],markercolor=:red)
  # scatter!(h,aspect_ratio=1)

  display(ci)
  display(cii)

end

str=("--------- Test for utm -----------")

if isequal(funcname,"utm") || isequal(funcname,"all") println(str)

  delta=1;
  lat0=-5;
  lon0=50;
  lat=[lat0;lat0;lat0+delta;lat0+delta;lat0];
  lon=[lon0;lon0+delta;lon0+delta;lon0;lon0];

  c=utm([lat lon]);
  p1=plot(c[:,1],c[:,2],aspect_ratio=1);
  display(p1);
  display(c);

end

str=("--------- Test for latlon2dist -----------")

if isequal(funcname,"latlon2dist") || isequal(funcname,"all") println(str)

  c1=[50 0];
  c2=[51 0];
  c=[c1;c2];
  lat=c[:,1];
  lon=c[:,2];

  dsph=latlon2dist(c1,c2);
  dsph=dsph[1];
  c=utm([lat lon]);
  dutm=coord2dist(c,c);
  dutm=dutm[1,2];
  err=abs(dutm-dsph)/((dutm+dsph)/2);
  println("error=",err);

end

str=("--------- Test for simuchol -----------")

if isequal(funcname,"simuchol") || isequal(funcname,"all") println(str)

  # Test univarié

  c=collect(0:0.01:2);
  n=length(c);
  modname=["nugC","gaussC"];
  modpar=[0.00001,[1,0.5]];
  nsim=10;
  z=simuchol(c,modname,modpar;nsim);
  p1=plot(c,z);
  display(p1);

  # Test multivarié

  c1=collect(0:0.01:2);c2=collect(0:0.01:2);
  c=[c1;c2];
  n1=length(c1);n2=length(c2);
  n=length(c);
  idx1=ones(n1);idx2=2*ones(n2);
  idx=[idx1;idx2];idx=Int64.(idx);

  modname="expoC";
  modpar=[1,1];
  A=[1.0 0.9;0.9 1.0];

  z=simuchol(c,modname,modpar;idx,A);

  p1=plot(z[1:201]);plot!(p1,z[202:402]);
  display(p1);
  println(cor(z[1:201],z[202:402]));

  # Test space-time

  modname="spherC/expoC"
  modpar=[1,0.5,30]
  x=collect(0:0.01:2);
  nx=length(x)
  t1=ones(nx);t2=2*ones(nx);
  c=[[x;x] [t1;t2]];
  z=simuchol(c,modname,modpar;st=true);
  p1=plot(x,[z[1:nx] z[nx+1:end]]);
  display(p1);
  println(cor(z[1:nx],z[nx+1:end]));

end

str=("--------- Test for simuseq -----------")

if isequal(funcname,"simuseq") || isequal(funcname,"all") println(str)

  # Test univarié

  c=collect(0:0.01:2);
  n=length(c);
  modname=["nugC","gaussC"];
  modpar=[1e-6,[1,0.5]];
  dmax=1;
  nmax=10;
  nsim=10;
  verb=false;
  z=simuseq(c,modname,modpar,dmax,nmax;nsim,verb);
  p1=plot(c,z);
  display(p1);

  # Test multivarié

  c1=collect(0:0.01:2);c2=collect(0:0.01:2);
  c=[c1;c2];
  n1=length(c1);n2=length(c2);
  n=length(c);
  idx1=ones(n1);idx2=2*ones(n2);
  idx=[idx1;idx2];idx=Int64.(idx);

  modname="expoC";
  modpar=[1,1];
  A=[1.0 0.9;0.9 1.0];
  dmax=1;
  nmax=10;
  verb=false;

  z=simuseq(c,modname,modpar,dmax,nmax;idx,A,verb);

  p1=plot(z[1:201]);plot!(p1,z[202:402]);
  display(p1);
  println(cor(z[1:201],z[202:402]));

  # Test space-time

  modname="spherC/expoC"
  modpar=[1,0.5,30]
  x=collect(0:0.01:2);
  nx=length(x)
  t1=ones(nx);t2=2*ones(nx);
  c=[[x;x] [t1;t2]];
  dmax=1;
  nmax=10;
  sc=0;
  verb=false;
  z=simuseq(c,modname,modpar,dmax,nmax;st=true,sc,verb);
  p1=plot(x,[z[1:nx] z[nx+1:end]]);
  display(p1);
  println(cor(z[1:nx],z[nx+1:end]));

end

str=("--------- Test for simucholcond -----------")

if isequal(funcname,"simucholcond") || isequal(funcname,"all") println(str)

  # Test univarié

  c=collect(0:0.01:2);ci=collect(0.1:0.5:1.9) .+0.001;
  n=length(c);ni=length(ci);
  modname=["nugC","gaussC"];
  modpar=[0.00001,[1,0.5]];
  nsim=10;
  zi=simuchol(ci,modname,modpar);
  z=simucholcond(c,ci,zi,modname,modpar;nsim);
  p1=plot(c,z);scatter!(p1,ci,zi);
  display(p1);

  # Test multivarié

  c=collect(0:0.01:2);ci=collect(0:0.01:2);
  n=length(c);ni=length(ci);
  idxii=Int64.(ones(n));idx00=Int64.(2*ones(ni));

  modname="expoC";
  modpar=[1,1];
  A=[1.0 0.9;0.9 1.0];

  zi=simuchol(ci,modname,modpar;idx=idxii,A);
  z=simucholcond(c,ci,zi,modname,modpar;idx=idx00,idxi=idxii,A);

  p1=plot(c,z);plot!(p1,c,zi);
  display(p1);
  println(cor(z,zi));

  # Test space-time

  modname=["nugCST","gaussC/expoC"]
  modpar=[0.000001,[1,0.2,30]]
  x=collect(0:0.01:2);
  nx=length(x)
  t1=ones(nx);t2=2*ones(nx);
  c=[[x;x] [t1;t2]];
  xi=collect(0.1:0.5:1.9) .+0.001;
  nxi=length(xi)
  ti=ones(nxi)
  ci=[xi ti]
  zi=simuchol(ci,["nugC","gaussC"],[0.000001,[1,0.2]]);
  dmax=1;
  nmax=10;
  z=simucholcond(c,ci,zi,modname,modpar;st=true);
  p1=plot(x,[z[1:nx] z[nx+1:end]]);
  scatter!(p1,ci[:,1],zi)
  display(p1);
  println(cor(z[1:nx],z[nx+1:end]));

end

str=("--------- Test for simuseqcond -----------")

if isequal(funcname,"simuseqcond") || isequal(funcname,"all") println(str)

  # Test univarié

  c=collect(0:0.01:2);ci=collect(0.1:0.5:1.9) .+0.001;
  n=length(c);ni=length(ci);
  modname=["nugC","gaussC"];
  modpar=[0.00001,[1,0.5]];
  dmax=1;
  nmax=10;
  nsim=10;
  verb=false;
  zi=simuchol(ci,modname,modpar);
  z=simuseqcond(c,ci,zi,modname,modpar,dmax,nmax;nsim,verb);
  p1=plot(c,z);scatter!(p1,ci,zi);
  display(p1);

  # Test multivarié

  c=collect(0:0.01:2);ci=collect(0:0.01:2);
  n=length(c);ni=length(ci);
  idxii=Int64.(ones(n));idx00=Int64.(2*ones(ni));

  modname="expoC";
  modpar=[1,1];
  A=[1.0 0.9;0.9 1.0];
  dmax=1;
  nmax=10;
  verb=false;

  zi=simuchol(ci,modname,modpar;idx=idxii,A);
  z=simuseqcond(c,ci,zi,modname,modpar,dmax,nmax;idx=idx00,idxi=idxii,A,verb);

  p1=plot(c,z);plot!(p1,c,zi);
  display(p1);
  println(cor(z,zi));

  # Test space-time

  modname=["nugCST","gaussC/expoC"]
  modpar=[0.000001,[1,0.2,30]]
  x=collect(0:0.01:2);
  nx=length(x)
  t1=ones(nx);t2=2*ones(nx);
  c=[[x;x] [t1;t2]];
  xi=collect(0.1:0.5:1.9) .+0.001;
  nxi=length(xi)
  ti=ones(nxi)
  ci=[xi ti]
  zi=simuchol(ci,["nugC","gaussC"],[0.000001,[1,0.2]]);
  dmax=1;
  nmax=10;
  sc=0;
  verb=false;
  z=simuseqcond(c,ci,zi,modname,modpar,dmax,nmax;st=true,sc,verb);
  p1=plot(x,[z[1:nx] z[nx+1:end]]);
  scatter!(p1,ci[:,1],zi)
  display(p1);
  println(cor(z[1:nx],z[nx+1:end]));

end

str=("--------- Test for duplicate -----------")

if isequal(funcname,"duplicate") || isequal(funcname,"all") println(str)

  c=[1;2;1;1];
  (idx1,idx2)=duplicate(c);
  display(c);
  display([idx1 idx2]);

  c=[1 1;2 1;1 1;3 2;1 1];
  (idx1,idx2)=duplicate(c);
  display(c);
  display([idx1 idx2]);

  c=[1 1;2 1;1 1;3 2;1 1];
  (idx1,idx2)=duplicate(c,c);
  display(c);
  display([idx1 idx2]);

end

str=("--------- Test for noidx2idx -----------")

if isequal(funcname,"noidx2idx") || isequal(funcname,"all") println(str)

  c1=1;c2=2;c3=[3;0];c4=4;
  z1=5;z2=6;z3=[7;0];z4=8;
  (c,z,idx)=noidx2idx(c1,z1,c2,z2,c3,z3,c4,z4);
  display([c z idx]);

  c1=[1 1];c2=[2 2];c3=[3 3;0 0];c4=[4 4];
  z1=5;z2=6;z3=[7;0];z4=8;
  (c,z,idx)=noidx2idx(c1,z1,c2,z2,c3,z3,c4,z4);
  display([c z idx]);

  c1=[1 1];c2=[];c3=[3 3;0 0];c4=[4 4];
  z1=5;z2=[];z3=[7;0];z4=8;
  (c,z,idx)=noidx2idx(c1,z1,c2,z2,c3,z3,c4,z4);
  display([c z idx]);

end

str=("--------- Test for coreg : simplified case -----------")

if isequal(funcname,"coreg") || isequal(funcname,"all") println(str)

  n=5;
  ndim=1;
  nv=2;
  c=rand(n,ndim);
  c=kron(ones(nv),c);
  z=randn(n);
  z=kron(ones(nv),z);
  idx=kron(collect(1:nv),ones(n));
  idx=Int64.(idx);
  idx=idx .+ 1 ;       # Do like if variable 1 is missing
  display([c z idx]);

  cl=collect(0:0.5:1);
  disp=true;

  (D,Va,O,h)=coreg(c,z,idx,cl;output="va",disp);
  display(D);display(Va);display(O);

  (D,Co,O,h)=coreg(c,z,idx,cl;output="co",disp);
  display(D);display(Co);display(O);

end

str=("--------- Test for coreg : real case with identical locations -----------")

if isequal(funcname,"coreg") || isequal(funcname,"all") println(str)

  n=200;
  ndim=2;
  nv=3;
  c=rand(n,ndim);
  c=kron(ones(nv),c);
  z=randn(n*nv);
  idx=kron(collect(1:nv),ones(n));
  idx=Int64.(idx);

  cl=collect(0:0.05:0.5);
  disp=true;

  (D,Va,O,h)=coreg(c,z,idx,cl;output="va",disp);
  display(D);display(Va);display(O);

  (D,Co,O,h)=coreg(c,z,idx,cl;output="co",disp);
  display(D);display(Co);display(O);

end

str=("--------- Test for coreg : real case with no similar locations -----------")

if isequal(funcname,"coreg") || isequal(funcname,"all") println(str)

  n=200;
  ndim=2;
  nv=3;
  c=rand(nv*n,ndim);
  z=randn(n*nv);
  idx=kron(collect(1:nv),ones(n));
  idx=Int64.(idx);

  cl=collect(0:0.05:0.5);
  disp=true;

  (D,Va,O,h)=coreg(c,z,idx,cl;output="va",disp);
  display(D);display(Va);display(O);

  (D,Co,O,h)=coreg(c,z,idx,cl;output="co",disp);
  display(D);display(Co);display(O);

end

str=("--------- Test for coregfit : case with collocated values -----------")

if isequal(funcname,"coregfit") || isequal(funcname,"all") println(str)

  n=200;
  ndim=2;
  nv=3;
  c=rand(n,ndim);
  c=kron(ones(nv),c);
  z=randn(n*nv);
  idx=kron(collect(1:nv),ones(n));
  idx=Int64.(idx);
  cl=collect(0:0.05:0.5);
  disp=true;
  verb=false;

  (D,Va,O,h1)=coreg(c,z,idx,cl;output="va",disp);
  modnameV=["nugV","expoV"];
  modparV=[1,[1,1]];
  (AV,_)=coregfit(D,Va,O,modnameV,modparV;h=h1,verb);
  display(AV[1]);
  display(AV[2]);

  (D,Co,O,h2)=coreg(c,z,idx,cl;output="co",disp);
  modnameC=["nugC","expoC"];
  modparC=[1,[1,1]];
  (AC,_)=coregfit(D,Co,O,modnameC,modparC;h=h2,verb);
  display(AC[1]);
  display(AC[2]);

end

str=("--------- Test for coregfit : case with no collocated values (covariograms) -----------")

if isequal(funcname,"coregfit") || isequal(funcname,"all") println(str)

  n=200;
  ndim=2;
  nv=3;
  c=rand(n*nv,ndim);
  z=randn(n*nv);
  idx=kron(collect(1:nv),ones(n));
  idx=Int64.(idx);
  cl=collect(0:0.05:0.5);
  disp=true;
  verb=false;

  (D,Co,O,h2)=coreg(c,z,idx,cl;output="co",disp);
  modnameC="expoC";
  modparC=[1,1];
  (AC,_)=coregfit(D,Co,O,modnameC,modparC;h=h2,verb);
  display(AC[1]);

end

str=("--------- Test for coregfit : case with partly collocated values (covariograms) -----------")

if isequal(funcname,"coregfit") || isequal(funcname,"all") println(str)

  n0=100;
  n=100;
  ndim=2;
  nv=3;

  c0=rand(n0,ndim);
  c1=rand(n,ndim);
  c2=rand(n,ndim);
  c3=rand(n,ndim);
  c=[c0;c1;c0;c2;c0;c3];
  z=randn((n+n0)*nv);
  idx=kron(collect(1:nv),ones(n+n0));
  idx=Int64.(idx);
  cl=collect(0:0.05:0.5);
  disp=true;
  verb=false;

  (D,Co,O,h2)=coreg(c,z,idx,cl;output="co",disp);
  modnameC=["nugC","expoC"];
  modparC=[1,[1,1]];
  (AC,_)=coregfit(D,Co,O,modnameC,modparC;h=h2,verb);
  display(AC[1]);
  display(AC[2]);

end

str=("--------- Test for datacheck -----------")

if isequal(funcname,"datacheck") || isequal(funcname,"all") println(str)

  c=rand(2,2);c=[c;c;c;c];idx=[1,1,1,2,2,2,3,3];
  z=rand(8);
  display([c z idx]);
  out=datacheck(c,z);
  display(out);
  out=datacheck(c,z;idx);
  display(out);

  z=Vector{Any}(undef,8);
  z[1:8]=rand(8);
  z[2]=missing;
  z[3]=NaN;
  z[4]=Inf;
  out=datacheck(c,z;idx);
  display([c z idx]);
  display(out);

end

str=("--------- Test for datastats -----------")

if isequal(funcname,"datastats") || isequal(funcname,"all") println(str)

  z=Vector{Union{Float64,Missing}}(undef,8);
  c=rand(2,2);c=[c;c;c;c];idx=[1,1,2,2,2,2,3,3];
  z[1:8]=rand(8);
  z[1]=Inf;
  z[2]=missing;
  z[3]=NaN;
  display([c z idx]);
  out=datastats(c,z);
  display(out);
  out=datastats(c,z;idx);
  display(out);

  c1=rand(10,2);c2=[c1[1:5,:];rand(5,2)];c3=[c2[1:5,:];rand(5,2)];
  z1=randn(10);z2=randn(10);z3=randn(10);
  (c,z,idx)=noidx2idx(c1,z1,c2,z2,c3,z3);
  display([c z idx]);
  out=datastats(c,z;idx);
  display(out);

end

str=("--------- Test for datapurge -----------")

if isequal(funcname,"datapurge") || isequal(funcname,"all") println(str)

  z=Vector{Union{Float64,Missing}}(undef,8);
  c=rand(2,2);c=[c;c;c;c];idx=[1,1,2,2,2,2,3,3];
  z[1:8]=rand(8);
  z[1]=Inf;
  z[2]=missing;
  z[3]=NaN;
  display([c z idx])
  (cnew,znew,idxnew)=datapurge(c,z;idx);
  display([cnew znew idxnew]);

end

str=("--------- Test for datamerge -----------")

if isequal(funcname,"datamerge") || isequal(funcname,"all") println(str)

  c=rand(2,2);c=[rand(2,2);c;c;c];idx=[1,1,2,2,2,2,3,3];
  z=rand(8);

  display([c z idx]);
  (cnew,znew,idxnew)=datamerge(c,z;idx);
  display([cnew znew idxnew]);

  display([c z]);
  (cnew,znew)=datamerge(c,z);
  display([cnew znew]);

end

str=("--------- Test for UT_c -----------")

if isequal(funcname,"UT_c") || isequal(funcname,"all") println(str)

  func="whatever";
  st=true;

  c=[];
  (c,n,ndim)=UT_c(func,c,[]);
  display(c);display([n ndim]);

  c=1;
  (c,n,ndim)=UT_c(func,c,[]);
  display(c);display([n ndim]);

  c=[1;2]
  (c,n,ndim)=UT_c(func,c,[]);
  display(c);display([n ndim]);

  c=[1 2]
  (c,n,ndim)=UT_c(func,c,[]);
  display(c);display([n ndim]);

  c=[1 2]
  (c,n,ndim)=UT_c(func,c,st);
  display(c);display([n ndim]);

end

str=("--------- Test for UT_z -----------")

if isequal(funcname,"UT_z") || isequal(funcname,"all") println(str)

  func="whatever";

  z=[];
  (z,n)=UT_z(func,z);
  display(z);display(n);

  z=1;
  (z,n)=UT_z(func,z);
  display(z);display(n);

  z=[1;2];
  (z,n)=UT_z(func,z);
  display(z);display(n);

end

str=("--------- Test for UT_idx -----------")

if isequal(funcname,"UT_idx") || isequal(funcname,"all") println(str)

  func="whatever";

  idx=[];
  (idx,n)=UT_idx(func,idx);
  display(idx);display(n);

  idx=1;
  (idx,n)=UT_idx(func,idx);
  display(idx);display(n);

  idx=[1;2];
  (idx,n)=UT_idx(func,idx);
  display(idx);display(n);

  idx=missing
  (idx,n)=UT_idx(func,idx);
  display(idx);display(n);

end

str=("--------- Test for UT_idxidxname -----------")

if isequal(funcname,"UT_idxidxname") || isequal(funcname,"all") println(str)

idx=[1;2;3];
idxname=["aa";"bb";"cc"];
(idx,idxname,n,nn)=UT_idxidxname("test",idx,idxname);
println(idx);
println(idxname);
println("n=",n,",","nn=",nn);

idx=[1;2;3];
idxname=[];
(idx,idxname,n,nn)=UT_idxidxname("test",idx,idxname);
println(idx);
println(idxname);
println("n=",n,",","nn=",nn);

idx=[1;2;5];
idxname=missing;
(idx,idxname,n,nn)=UT_idxidxname("test",idx,idxname);
println(idx);
println(idxname);
println("n=",n,",","nn=",nn);

end

str=("--------- Test for UT_c1c2 -----------")

if isequal(funcname,"UT_c1c2") || isequal(funcname,"all") println(str)

  func="whatever";
  st=true;

  c1=1; c2=2; 
  (c1,c2,n1,n2,ndim)=UT_c1c2(func,c1,c2,[]);
  display(c1);display(c2);display([n1 n2 ndim]);

  c1=1; c2=[2;3] ; 
  (c1,c2,n1,n2,ndim)=UT_c1c2(func,c1,c2,[]);
  display(c1);display(c2);display([n1 n2 ndim]);

  c1=1; c2=[]; 
  (c1,c2,n1,n2,ndim)=UT_c1c2(func,c1,c2,[]);
  display(c1);display(c2);display([n1 n2 ndim]);

  c1=[]; c2=[2;3]; 
  (c1,c2,n1,n2,ndim)=UT_c1c2(func,c1,c2,[]);
  display(c1);display(c2);display([n1 n2 ndim]);

  c1=[1;2]; c2=[3;4]; 
  (c1,c2,n1,n2,ndim)=UT_c1c2(func,c1,c2,[]);
  display(c1);display(c2);display([n1 n2 ndim]);

  c1=[1 1;3 4]; c2=[5 6;7 8]; 
  (c1,c2,n1,n2,ndim)=UT_c1c2(func,c1,c2,[]);
  display(c1);display(c2);display([n1 n2 ndim]);

end

str=("--------- Test for UT_czidx -----------")

if isequal(funcname,"UT_czidx") || isequal(funcname,"all") println(str)

  func="whatever";
  st=true;

  c=1;z=2;idx=3;
  (c,z,idx,n,ndim)=UT_czidx(func,c,z,idx,[]);
  display([c z idx]);
  display([n ndim]);

  c=[1;2];z=[3;4];idx=[4;5];
  (c,z,idx,n,ndim)=UT_czidx(func,c,z,idx,[]);
  display([c z idx]);
  display([n ndim]);

  c=[1 2;3 4];z=[5;6];idx=[7;8];
  (c,z,idx,n,ndim)=UT_czidx(func,c,z,idx,st);
  display([c z idx]);
  display([n ndim]);

  c=[1 2;3 4];z=[5;6];idx=[7;8];
  (c,z,idx,n,st)=UT_czidx(func,c,z,missing,st);
  display([c z]);
  display(idx);
  display([n ndim]);

end

str=("--------- Test for UT_modelCV -----------")

if isequal(funcname,"UT_modelCV") || isequal(funcname,"all") println(str)

func="whatever";

d=0;
display(typeof(d));
d=UT_modelCV(func,d,[],[],[]);
display(typeof(d));

end

str=("--------- Test for cz2vaco -----------")

if isequal(funcname,"cz2vaco") || isequal(funcname,"all") println(str)

  c=rand(1000,2);
  z=randn(1000);
  cl=collect(0:0.05:0.5);

  f=(z1,z2)-> 0.5*(z1-z2).^2;
  (dnew,vanew,onew)=cz2vaco(c,z,cl,f);
  (d,va,o)=variogram(c,z,cl);
  display([d dnew va vanew o onew]);
  @time cz2vaco(c,z,cl,f);
  @time variogram(c,z,cl);

  f=(z1,z2)-> z1*z2;
  (dnew,conew,onew)=cz2vaco(c,z,cl,f);
  (d,co,o)=covariogram(c,z,cl);
  display([d co o]);
  display([dnew conew onew]);
  @time cz2vaco(c,z,cl,f);
  @time variogram(c,z,cl);

end

str=("--------- Test for lincc -----------")

if isequal(funcname,"lincc") || isequal(funcname,"all") println(str)

  z1=randn(100);
  z2=z1+randn(100)/5;
  rlin=lincc(z1,z2);
  display(rlin);

end

str=("--------- Test for gaussmultmom_MC -----------")

  if isequal(funcname,"gaussmultmom_MC") || isequal(funcname,"all") println(str)

  f=(z1,z2)->z1^2; 
  fmean=gaussmultmom_MC(f)
  println("ftheor=$(1), fmean=$fmean");

  f=(z1,z2)->z1*z2; 
  fmean=gaussmultmom_MC(f;V=[1 0.5;0.5 1]) 
  println("ftheor=$(0.5), fmean=$fmean");

  f=(z1,z2)->z1+z2; 
  fmean=gaussmultmom_MC(f;m=[1;1]);
  println("ftheor=$(2), fmean=$fmean");

end

str=("--------- Test for colorplot -----------")

if isequal(funcname,"colorplot") || isequal(funcname,"all") println(str)

  c=rand(50,2);
  z= randn(50);
  idx=kron(collect(1:10),ones(5,1));
  idx=Int.(vec(idx));

  h1=colorplot(c,z); display(h1);
  h2=colorplot(c,z;idx); display(h2);

  idxname=["a";"b";"c";"d";"e";"f";"g";"h";"i";"j";]
  h3=colorplot(c,z;idx,idxname); display(h3);

end

str=("--------- Test for bubbleplot -----------")

if isequal(funcname,"bubbleplot") || isequal(funcname,"all") println(str)

  c=rand(50,2);
  z= randn(50);
  idx=kron(collect(1:10),ones(5,1));
  idx=Int.(vec(idx));

  h1=bubbleplot(c,z); display(h1);
  h2=bubbleplot(c,z;idx); display(h2);

  idxname=["a";"b";"c";"d";"e";"f";"g";"h";"i";"j";]
  h3=bubbleplot(c,z;idx,idxname); display(h3);

end

str=("--------- Test for valplot -----------")

if isequal(funcname,"valplot") || isequal(funcname,"all") println(str)

  c=rand(50,2);
  z= randn(50);
  idx=kron(collect(1:10),ones(5,1));
  idx=Int.(vec(idx));

  h1=valplot(c,z); display(h1);
  h2=valplot(c,z;idx); display(h2);

  idxname=["a";"b";"c";"d";"e";"f";"g";"h";"i";"j";]
  h3=valplot(c,z;idx,idxname); display(h3);

end

str=("--------- Test for scatterplot -----------")

if isequal(funcname,"scatterplot") || isequal(funcname,"all") println(str)

  c=rand(100,2);
  c=[c;c;c];
  z=randn(300);
  idx=Int.(kron([1,2,3],ones(100)));
  h=scatterplot(c,z,idx);
  display(h);

  c=rand(100,2);
  c=[c;c;c];
  z=randn(300);
  idx=Int.(kron([1,2,3],ones(100)));
  idxname=["a";"b";"c"];
  h=scatterplot(c,z,idx;idxname);
  display(h);

  c1=rand(50,2);
  c2=rand(50,2);
  c3=rand(50,2);
  c4=rand(50,2);
  c=[c1;c2;  c2;c3;  c1;c4];
  z=randn(300);
  idx=Int.(kron([1,2,3],ones(100)));
  h=scatterplot(c,z,idx;color=:green,alpha=1,markersize=2);
  display(h);

end

str=("--------- Test for histscaled -----------")

if isequal(funcname,"histscaled") || isequal(funcname,"all") println(str)

  n=1000;
  z=randn(n);
  z=sort(z);
  (cl,fr1,h)=histscaled(z;disp=true);
  w=ones(n)/n;

  (cl,fr2,h)=histscaled(z;w,disp=true);
  display([fr1 fr2])
  plot!(h,z,gausspdf.(z))

end

str=("--------- Test for czidx2coll -----------")

if isequal(funcname,"czidx2coll") || isequal(funcname,"all") println(str)

  c1=rand(2,2);
  c2=rand(2,2);
  c3=rand(2,2);
  c4=rand(2,2);
  z=randn(12);
  idx=Int.(kron(1:3,ones(4)));

  c=[c1;c2  ;  c3;c1 ;  c1;c4];
  (csub,Zsub,idxnum)=czidx2coll(c,z,idx);
  display([c z idx]);
  display([csub Zsub]);
  display(idxnum);

  c=[c1;c2;  c3; c1[[2],:];c1[[1],:] ;  c1;c4];
  (csub,Zsub,idxnum)=czidx2coll(c,z,idx);
  display([c z idx]);
  display([csub Zsub]);
  display(idxnum);

  c=[c1;c2  ;  c3;c4  ;  c2;c1];
  (csub,Zsub,idxnum)=czidx2coll(c,z,idx);
  display([c z idx]);
  display([csub Zsub]);
  display(idxnum);

  c=rand(12,2);
  (csub,Zsub,idxnum)=czidx2coll(c,z,idx);
  display([c z idx]);
  display([csub Zsub]);
  display(idxnum);

  c=rand(4,2);c=[c;c;c]
  (csub,Zsub,idxnum)=czidx2coll(c,z,idx);
  display([c z idx]);
  display([csub Zsub]);
  display(idxnum);

end

str=("--------- Test for coll2czidx -----------")

if isequal(funcname,"coll2czidx") || isequal(funcname,"all") println(str)

c=[1;2;3]; Z=rand(3,2); 
(cvec,zvec,idx)=coll2czidx(c,Z);
display([c Z]); 
display([cvec zvec idx]);

c=rand(3,2); Z=rand(3,2); 
(cvec,zvec,idx)=coll2czidx(c,Z);
display([c Z]); 
display([cvec zvec idx]);

c=rand(3,2)
Z=[1 2; nothing missing;NaN Inf];
display([c Z]); 
display([cvec zvec idx]);

end

str=("--------- Test for csv2cleandata -----------")

if isequal(funcname,"csv2cleandata") || isequal(funcname,"all") println(str)

  contentdir=@__DIR__     # get the path to the "runtests.jl" function (see also @__FILE__)
  currentdir=pwd()        # store the current path
  cd(contentdir)          # switch to the test folder

  filepath="test.csv";
  missingstring=["-9999","NA","NaN", ""];
  (df,A,head)=csv2cleandata(filepath;missingstring);
  display(df);
  display(A);
  display(head);

  cd(currentdir)          # switch back to the current path

end

str=("--------- Test for content -----------")

if isequal(funcname,"content") || isequal(funcname,"all") println(str)

  funcinfo=content();
  display(funcinfo);

end

str=("--------- Test for boxwhiskerplot -----------")

if isequal(funcname,"boxwhiskerplot") || isequal(funcname,"all") println(str)

  z=exp.(randn(60));
  h=boxwhiskerplot(z);
  display(h);

  idx=Int.([1*ones(30);4*ones(30)]);
  h=boxwhiskerplot(z;idx);
  display(h);
  
  idx=Int.([1*ones(20);2*ones(20);4*ones(20)]);
  h=boxwhiskerplot(z;idx);
  display(h);
  
  idx=Int.([1*ones(15);2*ones(15);3*ones(15);4*ones(15)]);
  h=boxwhiskerplot(z;idx);
  display(h);

  idx=Int.([1*ones(10);2*ones(10);3*ones(10);4*ones(10);5*ones(10);6*ones(10)]);
  idxname=["n°1";"n°2";"n°3";"n°4";"n°5";"n°6"];
  h=boxwhiskerplot(z;idx,idxname);
  display(h);
  
end

str=("--------- Test for loglike -----------")

if isequal(funcname,"loglike") || isequal(funcname,"all") println(str)

  z=randn(100);
  f=gausspdf;
  mm=collect(-10:0.25:10);
  logL=[];
  for i in 1:length(mm)
      push!(logL,loglike(f,z;m=mm[i],v=1));
  end
  h=plot(mm,logL);
  display(h);

  maxL=findmax(logL);
  mest=mm[maxL[2]];
  println("m estimated = ",mest)

end

str=("--------- Test for boxcox -----------")

if isequal(funcname,"boxcox") || isequal(funcname,"all") println(str)

  z=exp.(randn(1000));
  pow=0;
  zbox=boxcox(z,pow);
  h=histogram(zbox);
  display(h);

end

str=("--------- Test for boxcoxinv -----------")

if isequal(funcname,"boxcoxinv") || isequal(funcname,"all") println(str)

  z=exp.(randn(1000));
  pow=0;
  zbox=boxcox(z,pow);
  zz=boxcoxinv(zbox,pow)
  display([z zz]);

end

str=("--------- Test for kriging -----------")

if isequal(funcname,"kriging") || isequal(funcname,"all") println(str)

  ck=collect(0:0.1:3);
  c=[0;1;2;3];
  z=[0.5;1;0.5;1];
  dmax=Inf; nmax=Inf;

  # test for variogram and covariogram

  modname=["nugC","expoC"]; modpar=[1,[1,1]];
  (zk1,vk1)=kriging(ck,c,z,modname,modpar,dmax,nmax);
  modname=["nugV","expoV"]; modpar=[1,[1,1]];
  (zk2,vk2)=kriging(ck,c,z,modname,modpar,dmax,nmax);
  display([zk1 zk2 vk1 vk2]);

  # tests for various polynomial degrees

  modname=["nugV","expoV"]; modpar=[1,[1,1]];
  (zk1,vk1)=kriging(ck,c,z,modname,modpar,dmax,nmax;poly=0);
  (zk2,vk2)=kriging(ck,c,z,modname,modpar,dmax,nmax;poly=1);
  (zk3,vk3)=kriging(ck,c,z,modname,modpar,dmax,nmax;poly=2);
  display([zk1 zk2 zk3 vk1 vk2 vk3])
  p1=plot(ck,[zk1 zk2 zk3]);
  display(p1);

  # test for multivariate case

  modname=["nugV","expoV"]; modpar=[1,[1,1]];
  A=[[1 0 ; 0 1],[1 0 ; 0 1]];
  uk=Int.(ones(size(ck,1))); 
  u=[1,1,2,2];

  (zk0,vk0)=kriging(ck,c,z,modname,modpar,dmax,nmax);
  (zk1,vk1)=kriging(ck,c,z,modname,modpar,dmax,nmax;idxk=uk,idx=u,A);
  (zk2,vk2)=kriging(ck,c,z,modname,modpar,dmax,nmax;idxk=2*uk,idx=u,A);
  display([zk0 zk1 zk2 vk0 vk1 vk2]);
  p1=plot(ck,[zk0 zk1 zk2]);
  display(p1);

  # test for filtering mean and model (univariate case)

  modname=["nugC","expoC"]; modpar=[1,[1,1]];
  (zk_al,vk_al)=kriging(ck,c,z,modname,modpar,dmax,nmax);
  (zk_mu,vk_mu)=kriging(ck,c,z,modname,modpar,dmax,nmax;filtmean=0);
  (zk_mo,vk_mo)=kriging(ck,c,z,modname,modpar,dmax,nmax;filtmod=[0,0]);
  display([zk_al zk_mu+zk_mo zk_mu zk_mo])
  display([vk_al vk_mu vk_mo])

  # test for filtering mean and model (multivariate case)

  modname=["nugC","expoC"]; modpar=[1,[1,1]];
  A=[[1 0 ; 0 1],[1 0 ; 0 1]];
  uk=Int.(ones(size(ck,1))); 
  u=[1,1,2,2];

  (zk0,vk0)=kriging(ck,c,z,modname,modpar,dmax,nmax);
  (zk_al,vk_al)=kriging(ck,c,z,modname,modpar,dmax,nmax;idxk=uk,idx=u,A);
  (zk_mu,vk_mu)=kriging(ck,c,z,modname,modpar,dmax,nmax;idxk=uk,idx=u,A,filtmean=0);
  (zk_mo,vk_mo)=kriging(ck,c,z,modname,modpar,dmax,nmax;idxk=uk,idx=u,A,filtmod=[0,0]);
  display([zk0 zk_al zk_mu+zk_mo zk_mu zk_mo])
  display([vk0 vk_al vk_mu vk_mo])

  # test for space-time case - univariate case

  c=[[-1 -1];[0 -1];[1 -1];[-1 0];[1 0];[-1 1];[0 1];[1 1]];
  z=[-1.0,2.0,0.5,0.3,0.8,1.2,0.7,0.1];
  ck=[0 0];
  n=length(z); nk=size(ck,1)
  dmax=Inf; nmax=Inf;

  modname="gaussC";
  modpar=[1,1];
  (zk0,vk0)=kriging(ck,c,z,modname,modpar,dmax,nmax;st=false);
  display([zk0 vk0]);

  modname="gaussCST";
  modpar=[1,1,1];
  (zk0,vk0)=kriging(ck,c,z,modname,modpar,dmax,nmax;st=true,sc=1);
  display([zk0 vk0]);

  modname="gaussC/gaussC";
  modpar=[1,1,1];
  (zk0,vk0)=kriging(ck,c,z,modname,modpar,dmax,nmax;st=true,sc=1);
  display([zk0 vk0]);

  # test for space-time case - multivariate case

  modname="gaussC/gaussC";
  modpar=[1,1,1];
  A=[1 0.8;0.8 2];
  idxk=Int.(ones(nk))
  idx=Int.(ones(n))
  (zk0,vk0)=kriging(ck,c,z,modname,modpar,dmax,nmax;idxk,idx,A,st=true,sc=1);
  display([zk0 vk0]);

  modname="gaussC/gaussC";
  modpar=[1,1,1];
  A=[1 0.8;0.8 2];
  idxk=Int.(2*ones(nk))
  idx=Int.(2*ones(n))
  (zk0,vk0)=kriging(ck,c,z,modname,modpar,dmax,nmax;idxk,idx,A,st=true,sc=1);
  display([zk0 vk0]);

end

str=("--------- Test for krigingME -----------")

if isequal(funcname,"krigingME") || isequal(funcname,"all") println(str)

  ck=collect(0:0.1:3);
  c=[0;1;2;3];
  z=[0.5;1;0.5;1];
  dmax=100; nmax=100;

  modname="expoC"; modpar=[1,1];
  (zk0,vk0)=kriging(ck,c,z,modname,modpar,dmax,nmax);
  v=zeros(size(c,1))
  (zk1,vk1)=krigingME(ck,c,z,v,modname,modpar,dmax,nmax);

  v=zeros(size(c,1)).+1
  modname="expoC"; modpar=[1,1];
  (zk2,vk2)=krigingME(ck,c,z,v,modname,modpar,dmax,nmax);
  modname=["nugC","expoC"]; modpar=[1,[1,1]];
  (zk3,vk3)=kriging(ck,c,z,modname,modpar,dmax,nmax;filtmod=[0 1]);

  display([zk0 zk1 zk2 vk0 vk1 vk2]);
  display([zk2 zk3 vk2 vk3]);
  p1=plot(ck,[zk0 zk1 zk2])
  display(p1)

  # test for space-time multivariate case

  c=[[-1 -1];[0 -1];[1 -1];[-1 0];[1 0];[-1 1];[0 1];[1 1]];
  z=[-1.0,2.0,0.5,0.3,0.8,1.2,0.7,0.1];
  ck=[0 0];
  n=length(z); nk=size(ck,1)
  dmax=Inf; nmax=Inf;
  modname="gaussCST";
  modpar=[1,1,1];
  A=[1 0;0 2];
  idxk=Int.(ones(nk))
  idx=Int.(ones(n))
  
  (zk0,vk0)=kriging(ck,c,z,modname,modpar,dmax,nmax;idxk,idx,A,st=true,sc=1);

  v=zeros(n)
  (zk1,vk1)=krigingME(ck,c,z,v,modname,modpar,dmax,nmax;idxk,idx,A,st=true,sc=1);

  v=zeros(n).+1
  (zk2,vk2)=krigingME(ck,c,z,v,modname,modpar,dmax,nmax;idxk,idx,A,st=true,sc=1);

  modname=["nugCST","gaussCST"];modpar=[1,[1,1,1]]
  A=[[1 0;0 2],[1 0;0 2]];
  (zk3,vk3)=kriging(ck,c,z,modname,modpar,dmax,nmax;idxk,idx,A,st=true,sc=1,filtmod=[0 1]);

  display([zk0 zk1 zk2 vk0 vk1 vk2]);
  display([zk2 zk3 vk2 vk3]);

end

str=("--------- Test for UT_modA -----------")

if isequal(funcname,"UT_modA") || isequal(funcname,"all") println(str)

println("--- case 1a ---")
modname="expoC"
modpar=[1,1]
(modname,modpar,A,nmod)=UT_modA(funcname,modname,modpar,[])
display(modname); display(modpar); display(A); display(nmod)

println("--- case 1b ---")
modname=["expoC"]
modpar=[[1,1]]
(modname,modpar,A,nmod)=UT_modA(funcname,modname,modpar,[])
display(modname); display(modpar); display(A); display(nmod)

println("--- case 2a ---")
modname="expoC"
modpar=[1,1]
A=[1 0;0 1]
(modname,modpar,A,nmod)=UT_modA(funcname,modname,modpar,A)
display(modname); display(modpar); display(A); display(nmod)

println("--- case 2b ---")
modname=["expoC"]
modpar=[[1,1]]
A=[[1 0;0 1]]
(modname,modpar,A,nmod)=UT_modA(funcname,modname,modpar,A)
display(modname); display(modpar); display(A); display(nmod)

println("--- case 3a ---")
modname=["nugC","expoC"]
modpar=[1,[1,1]]
(modname,modpar,A,nmod)=UT_modA(funcname,modname,modpar,[])
display(modname); display(modpar); display(A); display(nmod)

println("--- case 3b ---")
modname=["nugC","expoC"]
modpar=[1,[1,1]]
A=[[1 0;0 1],[1 0;0 1]]
(modname,modpar,A,nmod)=UT_modA(funcname,modname,modpar,A)
display(modname); display(modpar); display(A); display(nmod)

end

str=("--------- Test for modelST -----------")

if isequal(funcname,"modelST") || isequal(funcname,"all") println(str)

ds=collect(0:0.01:1.2);
dt=collect(0:0.01:1);
(D,Ds,Dt)=grid2D(ds,dt);

modname="gaussCST"
modpar=[1,1,1]
K=modelST(Ds,Dt,modname,modpar)
h=heatmap(ds,dt,K;xlabel="space",ylabel="time")
display(h)
println(max(K...))

modname="nugCST"
modpar=1
K=modelST(Ds,Dt,modname,modpar)
h=heatmap(ds,dt,K;xlabel="space",ylabel="time")
display(h)
println(max(K...))

modname="nugC/nugC"
modpar=[1,1]
K=modelST(Ds,Dt,modname,modpar)
h=heatmap(ds,dt,K;xlabel="space",ylabel="time")
display(h)
println(max(K...))

modname=["nugC/nugC","/spherC"]
modpar=[[1],[1,1]]
K=modelST(Ds,Dt,modname,modpar)
h=heatmap(ds,dt,K;xlabel="space",ylabel="time")
display(h)
println(max(K...))

modname=["nugC/nugC","/spherC","gaussCST"]
modpar=[[1],[1,1],[1,1,1]]
K=modelST(Ds,Dt,modname,modpar)
h=heatmap(ds,dt,K;xlabel="space",ylabel="time")
display(h)
println(max(K...))

end

str=("--------- Test for pause -----------")

if isequal(funcname,"pause") || isequal(funcname,"all") println(str)

display("test currently not active to avoid meaningless stopping here")
# pause()
# pause(color=:red)
# pause(msg="Waiting for Enter...")
# pause(msg="Waiting for Enter...",color=:red)

end

str=("--------- Test for nearestneigh -----------")

if isequal(funcname,"nearestneigh") || isequal(funcname,"all") println(str)

  dmax=Inf;nmax=Inf;pow=100

  ck=0;
  c=[1;2;3];
  z=[pi;1;2];
  zkIDW=invdist(ck,c,z,dmax,nmax,pow;);
  zkNN=nearestneigh(ck,c,z)
  display([zkIDW zkNN]);

  ck=[0 0];
  c=[[0 1];[1 1];[2 1]];
  z=[pi;1;2];
  zkIDW=invdist(ck,c,z,dmax,nmax,pow);
  zkNN=nearestneigh(ck,c,z)
  display([zkIDW zkNN]);

  ck=[0 0];
  c=[[0 1];[0 1];[1 1];[1 1]];
  z=[pi;exp(1);1;2];
  zkIDW=invdist(ck,c,z,dmax,nmax,pow);
  zkNN=nearestneigh(ck,c,z)
  display([zkIDW zkNN]);

  st=true
  ck=[0 0];
  c=[[0 1];[1 0];[1 1]];
  z=[pi;exp(1);2];
  zkIDW=invdist(ck,c,z,dmax,nmax,pow;st,sc=1);
  zkNN=nearestneigh(ck,c,z;st,sc=1)
  display([zkIDW zkNN]);

end

str=("--------- Test for printcount -----------")

if isequal(funcname,"printcount") || isequal(funcname,"all") println(str)

  n=100;
  for i in 1:n 
    sleep(0.01);
    printcount(i,n) 
  end

  delay=0.01;
  msg="iteration";
  color=:red;
  for i in 1:n 
    printcount(i,n;delay,msg,color) 
  end

end

str=("--------- Test for BDFgauss -----------")

if isequal(funcname,"BDFgauss") || isequal(funcname,"all") println(str)

  m=1;v=2;mc=[2;3];vc=[0.5;0.5];disp=true; 
  (mf,vf)=BDFgauss(m,v,mc,vc;disp);

  m=1;v=2;mc=[2;3;-0.25];vc=[0.5;0.5;0.9];disp=true; 
  (mf,vf)=BDFgauss(m,v,mc,vc;disp);

end

str=("--------- Test for BDF2ME -----------")

if isequal(funcname,"BDF2ME") || isequal(funcname,"all") println(str)

  m=1;v=1;mf=1.1;vf=0.9;disp=true; 
  (me,ve)=BDF2ME(m,v,mf,vf;disp);

end

str=("--------- Test for codeblocks -----------")

if isequal(funcname,"codeblocks") || isequal(funcname,"all") println(str)

  funcinfo=content(;verb=false);
  n=size(funcinfo,1)
  for i in 1:n
    if !occursin("codeblocks",funcinfo[i,2]) && !occursin("Spasta.jl",funcinfo[i,2])
      display("===== i=$i - $(funcinfo[i,2])")
      codeblocks(funcinfo[i,2] * ".jl");
    end
  end

end

str=("--------- Test for polygonplot -----------")

if isequal(funcname,"polygonplot") || isequal(funcname,"all") println(str)

  x=[0.8,0.5,0.2,0.8]; y=[0.8,0.2,0.7,0.8];
  n=200; rx=rand(n,1); ry=rand(n,1);

  h=scatter(rx,ry); 
  h=polygonplot(x,y,h;alphaout=1);
  display(h);

  h=scatter(rx,ry);
  h=polygonplot(x,y,h;alphain=1);
  display(h);

  h=scatter(rx,ry);
  h=polygonplot(x,y,h;alphain=0.4,colorin=:red);
  display(h);

end

str=("--------- Test for randpolygon -----------")

if isequal(funcname,"randpolygon") || isequal(funcname,"all") println(str)

  x=[0.7,1,0.7,0.4,0.2]; 
  y=[0,0.5,1,0.8,0.3];
  n=1000;
  r=randpolygon(n,x,y);
  h=scatter(r[:,1],r[:,2];label=false); 
  h=polygonplot(x,y,h); 
  display(h);

  x=[0.7,1,0.7,0.4,0.2]; 
  y=[0,0.5,1,0.8,0.3];
  n=1000; r=randpolygon(n,x,y;algo="quasi");
  h=scatter(r[:,1],r[:,2];label=false); 
  h=polygonplot(x,y,h); 
  display(h);

  x=[0.1,0.9,0.7,0.9,0.1,0.5]
  y=[0.9,0.9,0.4,0.1,0.1,0.6]
  n=1000;
  r=randpolygon(n,x,y);
  h=scatter(r[:,1],r[:,2];label=false); 
  h=polygonplot(x,y,h); 
  display(h);

  x=[0.1,0.9,0.7,0.9,0.1,0.5]
  y=[0.9,0.9,0.4,0.1,0.1,0.6]
  n=1000; r=randpolygon(n,x,y;algo="quasi");
  h=scatter(r[:,1],r[:,2];label=false); 
  h=polygonplot(x,y,h); 
  display(h);

end

str=("--------- Test for randsobol -----------")

if isequal(funcname,"randsobol") || isequal(funcname,"all") println(str)

  n=2^10; ndim=2; 
  r=randsobol(n,ndim);
  h=scatter(r[:,1],r[:,2];label=false);
  display(h)

end

str=("--------- Test for ispip -----------")

if isequal(funcname,"ispip") || isequal(funcname,"all") println(str)

  x=[0.1,0.9,0.7,0.9,0.1,0.5];
  y=[0.9,0.9,0.4,0.1,0.1,0.6];
  loc=collect(0:0.1:1);
  (c,X,Y)=grid2D(loc,loc);

  bitvec=ispip(c,x,y);
  c_in=c[bitvec,:]; c_out=c[.!bitvec,:];
  h=plot();
  scatter!(h,c_in[:,1],c_in[:,2];markercolor=:blue,legend=false);
  scatter!(h,c_out[:,1],c_out[:,2];markercolor=:red,legend=false);
  h=polygonplot(x,y,h); display(h);

end

str=("--------- Test for gridpolygon -----------")

if isequal(funcname,"gridpolygon") || isequal(funcname,"all") println(str)

  x=[0.1,0.9,0.7,0.9,0.1,0.5]; 
  y=[0.9,0.9,0.4,0.1,0.1,0.6];
  dx=dy=0.07; c=gridpolygon(x,y,dx,dy);
  h=scatter(c[:,1],c[:,2];legend=false);
  h=polygonplot(x,y,h); display(h);

end

str=("--------- Test for UT_polygon -----------")

if isequal(funcname,"UT_polygon") || isequal(funcname,"all") println(str)

x=[0,0.5,1,1,0,0];
y=[1,1,1,0,0,1];
display([x y])
(x,y,n)=UT_polygon("UT_polygon",x,y);
display([x y])

x=[0.5,1,1,0,0];
y=[1,1,0,0,1];
display([x y])
(x,y,n)=UT_polygon("UT_polygon",x,y);
display([x y])

end

str=("--------- Test for pcaplot -----------")

if isequal(funcname,"pcaplot") || isequal(funcname,"all") println(str)

n=100; p=5; A=randn(p,p); C=A'*A;  
L=cholesky(C).L;                   
X=Array{Float64}(undef,n,p);
for i in 1:n xi=L*randn(p,1); X[i,:]=xi'; end

L=cholesky(C).L;                   
X=Array{Float64}(undef,n,p);
for i in 1:n xi=L*randn(p,1); X[i,:]=xi'; end

colname=["a","b","c","d","e"];
(Y,ratio,h)=pcaplot(X;colname); 
display(h);

(Y,ratio,h)=pcaplot(X;minratio=0.8); 
display(size(Y)); display(ratio);

end

str=("--------- Test for crossvalid -----------")

if isequal(funcname,"crossvalid") || isequal(funcname,"all") println(str)

c=rand(10,2); z=randn(10); dmax=Inf; nmax=Inf; s=1; deg=[1 0; 0 1];

(zcross,rmse)=crossvalid(nearestneigh,[],c,z;st=true,sc=1);
display([z zcross]); display(rmse);

(zcross,rmse)=crossvalid(invdist,[],c,z,dmax,nmax,2;verb=true);
display([z zcross]); display(rmse);

(zcross,rmse)=crossvalid(kernelsmoothing,[],c,z,dmax,nmax,1);
display([z zcross]); display(rmse);

(zcross,rmse)=crossvalid(localregression,[],c,z,dmax,nmax,s,deg); 
display([z zcross]); display(rmse);

Y=rand(10,2); 
(zcross,rmse)=crossvalid(gwregression,[],c,z,[],Y,dmax,nmax,1,deg);
display([z zcross]); display(rmse);

modname=["nugC","expoC"]; modpar=[1,[1,1]];
(zcross,rmse)=crossvalid(kriging,[],c,z,modname,modpar,dmax,nmax);
display([z zcross]); display(rmse);

v=rand(10);
(zcross,rmse)=crossvalid(krigingME,[],c,z,v,modname,modpar,dmax,nmax);
display([z zcross]); display(rmse);

end

str=("--------- Test for cdf2pdf -----------")

if isequal(funcname,"cdf2pdf") || isequal(funcname,"all") println(str)

z1=collect(0:0.1:1);z2=collect(1.1:0.1:2);
z=[z1;z2];  
ftrue=[z1;2 .- z2];
F=pdf2cdf(z,ftrue);
f=cdf2pdf(z,F);
h=plot(z,[f ftrue],label=["estimated" "true"]); 
display(h);

z1=collect(-4:0.2:4); z2=collect(-5:0.2:5); 
F1=gausscdf.(z1); F2=gausscdf.(z2);
f1=cdf2pdf(z1,F1); f2=cdf2pdf(z2,F2); 
ftrue1=gausspdf.(z1); ftrue2=gausspdf.(z2);
h1=plot(z1,[f1 ftrue1],label=["estimated1" "true"]); 
h2=plot(z2,[f2 ftrue2],label=["estimated2" "true"]); 
display(h1); display(h2);

end

str=("--------- Test for gausstransform -----------")

if isequal(funcname,"gausstransform") || isequal(funcname,"all") println(str)

f=x->x*sqrt(5);
m=0; v=0.2;
out=gausstransform(f,m,v);
h=plot(out.y,out.fy;title="transformed pdf",legend=:none);
display(h);

f=x->exp.(x)
m=0; v=0.2;
out=gausstransform(f,m,v);
h=plot(out.y,out.fy;title="transformed pdf",legend=:none);
display(h);

end

str=("--------- Test for polygonaverage -----------")

if isequal(funcname,"polygonaverage") || isequal(funcname,"all") println(str)

xp=[0.1,0.9,0.7,0.9,0.1,0.5]; yp=[0.9,0.9,0.4,0.1,0.1,0.6];
c=rand(20,2); modname="expoC"; modpar=[1,0.5]; 
z=simuchol(c,modname,modpar); 
h1=scatter(c[:,1],c[:,2];markercolor=:red,legend=:none); 
h1=polygonplot(xp,yp,h1;colorin=:blue,alphain=0.1,legend=:none); 
plot!(h1;xlims=(0,1),ylims=(0,1)); display(h1); 

(mp,vp)=polygonaverage(xp,yp,c,z,modname,modpar)
display([mp vp]);

idxp=1; idx=Int.(ones(size(c,1))); A=[1 0;0 1]; 
(mp,vp)=polygonaverage(xp,yp,c,z,modname,modpar;idxp,idx,A);
display([mp vp]);

end

str=("--------- End of test -----------")

println(str)

return nothing
end

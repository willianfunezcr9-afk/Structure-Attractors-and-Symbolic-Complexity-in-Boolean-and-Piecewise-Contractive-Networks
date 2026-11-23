U=0.5;
T=15;
t=(1:T);
V=5;
alpha=zeros(1,10);
C=zeros(10,T);
Cmax=zeros(1,10);
rho=zeros(10,T);
for a=0:0.1:0.9;
 n=round(a*10)+1;
 x=[0 1-a];
 rho=0.18*length(find(x-a<U & U<=x))/2;
 C(n,1)=(1+rho)^V;
   for tau=2:T,
     L=2^tau;
     for k=0:L-1,
        ep=Bin(k,tau);
        x(k+1)=(1-a)*sum((a.^(0:tau-1)).*ep);
     endfor
     rho=0.18*length(find(x-a^tau < U & U<=x))/L;
     C(n,tau)=C(n,tau-1)*(1+rho)^V;
   endfor
 y=log(C(n,T)-C(n,1:T-1));
 s=regresion((1:T-1),y);
 alpha(n)=s(1);
 Cmax(n)=C(n,T);
endfor



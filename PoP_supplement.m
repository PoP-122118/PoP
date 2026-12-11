function bounds_test
% Classifies the solution in accordance with the definitions of the paper,
% calculates the bounds of motion and, if appropriate, the period, drift,
% and adiabatic invariant. The units are assumed to be SI-like (e.g.
% [E]=[V]*[B]). Makes a plot of the numerically computed trajectory with 
% the bounds of motion.
%
% uses "ellipticPi" to compute the elliptic integral of the third kind
% which requires that **Symbolic package** is installed
%
clear
global q m E0x B0 ex c;
tol=1.0E-10; %assumed tolerance for "roots" output and other numerical calculations
% examples of the conditions for different types of solutions
% meandering solution with negative gamma: q=1.73;m=0.63;c=51,B0=1.23; ex=-0.5; E0x=-95; x0=-41; vx0=3.4; vy0=46;
% gyrating solution: q=1.73;m=0.63;c=51,B0=1.23; ex=-0.5; E0x=-2; x0=1; vx0=3.4; vy0=4;
% 2-roots unstable bounded on the right (x<x_1): q=1.73;m=0.63;c=51,B0=1.23; ex=0.5; E0x=-95; x0=-41; vx0=3.4; vy0=46;
% 2-roots unstable bounded on the left (x>x_2): q=1.73;m=0.63;c=51,B0=1.23; ex=0.5; E0x=-2; x0=1; vx0=3.4; vy0=46;

% particle properties
q=1.73;
m=0.63;
c=51;

% field parameters
B0=1.23;
ex=-0.5;
E0x=95;

% initial conditions
x0=-41;
vx0=3.4;
vy0=46;

v0=sqrt(vx0^2+vy0^2);
if v0 >= c
 error(' v0 > c !')
end
gm_i=1/sqrt(1-v0^2/c^2);
x_st=x0+gm_i*m*vy0/(q*B0);

alp=m*ex/(q*B0^2);
d=(E0x+ex*x_st)/(B0*c);
gm=(1+(vy0/c)*d-0.5*alp*(vy0/c)^2*gm_i  )*gm_i;
fprintf('alpha= %f  delta=  %f   gamma = %f\n',alp,d,gm)

[t,r]=ode45(@lorentzR, [0 20], [x0 0 vx0 vy0], odeset('RelTol',1.0e-12,'AbsTol',1.0e-14));
[t1,r1]=ode45(@lorentzR, [0 -20], [x0 0 vx0 vy0], odeset('RelTol',1.0e-12,'AbsTol',1.0e-14));
rel=sqrt(1-(r(:,3).^2+r(:,4).^2)/c^2);
Py=m*r(:,4)./rel+q*B0*r(:,1);
m1=min(min(r(:,2)),min(r1(:,2)));
m2=max(max(r(:,2)),max(r1(:,2)));

% checking the discriminant

del=4*(gm^2-1)*(alp^2-2*gm*alp+1)^2;
A1=-4*(gm*alp^3+(5-8*gm^2)*alp^2+(4*gm^2-1)*gm*alp+2*gm^2-3 );
A2=alp^2-20*alp*gm+4*gm^2-12;
del=del+A1*d^2+A2*d^4+4*d^6;
if del == 0
    error('conditions are right on the instability threshold!')
end


% this is computing the bounds of motion
a1=0.25*alp^2;
a2=alp*d;
a3=alp*gm+d^2-1;
a4=2*d*gm;
a5=gm^2-1;
xtmp=roots([a1 a2 a3 a4 a5]);

if del < 0
 % case of 2 real roots
  disp('unstable, 2 complex roots')
l=0;
for k=1:4
 if abs(imag(xtmp(k))) < tol
  l=l+1;
  xx(l)=xtmp(k);
 end
end
if l~=2
error('something not normal in the 2 root case')
end
   x1=m*c*min(xx(1)/q,xx(2)/q)/B0+x_st;
   x2=m*c*max(xx(1)/q,xx(2)/q)/B0+x_st;
   if x0 <= x1+tol
       disp('bounded on the right')
   plot(r(:,1),r(:,2),'b',r1(:,1),r1(:,2),'b',[x1 x1], [m1 m2],[x_st x_st], [m1 m2],'k--')
   elseif x0 >= x2-tol
       disp('bounded on the left')
   plot(r(:,1),r(:,2),'b',r1(:,1),r1(:,2),'b',[x2 x2], [m1 m2],[x_st x_st], [m1 m2],'k--')
   else
   error('something unusual in the 2-root case')
   end
elseif (abs(imag(xtmp(1))) > tol) && (abs(imag(xtmp(2))) > tol) && (abs(imag(xtmp(3))) > tol) && (abs(imag(xtmp(4))) > tol)
%case of 4 complex roots
 disp('unstable solution - 4 complex roots; unbounded on both sides')
plot(r(:,1),r(:,2),'b',r1(:,1),r1(:,2),'b')
else
  xx=sort(xtmp); % if all 4 roots are real x2 is x_min and x3 is x_max
 x1=m*c*xx(1)/(q*B0)+x_st;
 x2=m*c*xx(2)/(q*B0)+x_st;
 x3=m*c*xx(3)/(q*B0)+x_st;
 x4=m*c*xx(4)/(q*B0)+x_st;
  if (x0 >= x2-tol) && (x0 <= x3+tol)
% case of four real roots
%disp('stable solution')
plot(r(:,1),r(:,2),'b',r1(:,1),r1(:,2),'b',[x2 x2], [m1 m2],[x3 x3], [m1 m2],[x_st x_st], [m1 m2],'k--')
 if xx(2)*xx(3) > 0
 disp('stable meandering solution')
 else
 disp('stable gyrating solution')
 end
 [T V I]=period_drift_inv(alp,d,gm,xx);
% conversion to "real" units
T=T*m/(abs(q)*B0);
V=V*c;
I=I*m*c^2/B0;
 disp('Period, drift, and adiabatic invariant')
 fprintf('T= %.12f, V=%.12f, I= %.12f \n',T,V,I)

elseif (x0 <= x1+tol)
 disp('unstable (bounded on the right) solution')
 plot(r(:,1),r(:,2),'b',r1(:,1),r1(:,2),'b',[x1 x1], [m1 m2],[x_st x_st], [m1 m2],'k--')
elseif (x0 >= x4-tol)
 disp('unstable (bounded on the left) solution')
 plot(r(:,1),r(:,2),'b',r1(:,1),r1(:,2),'b',[x4 x4], [m1 m2],[x_st x_st], [m1 m2],'k--')
else
    error('something weird in 4 real roots case')
end
end

end


function [T V I]=period_drift_inv(alp,d,gm,xx)
% Calculates the period, drift, and adiabatic invariant using the
% analytical expressions in terms of complete elliptic integrals.
% If either alpha or delta are small, uses series expansions.
% The output is non-dimensional.

if abs(alp) < 1.0E-4
 T0=2*pi/(1-d^2)^1.5;
T=T0*(gm+ 0.5*(alp/(1-d^2)^2)*(d^4+6*d^2*gm^2-0.5*d^2+1.5*gm^2-0.5 )  );
V=-d*(1+0.5*(alp/gm)*(3*gm^2+d^2-1)/(1-d^2) );
 IS=1.0/(1-d^2)^1.5;
I=IS*((gm^2+d^2-1)+0.5*gm*alp*( 2*d^4+d^2*(4*gm^2-1)+gm^2-1)/(1-d^2)^2 );

elseif abs(d) < 1.0E-4
 v0=sqrt(gm^2-1)/gm; % this is v0/c 
 if imag(v0) ~0
 error('gamma < 1 near zero drift case...')
 end
a_cr=sqrt((1-v0)/(1+v0));
tp1=sqrt(1-alp*a_cr);
tp2=sqrt(1-alp/a_cr);
S=tp1*tp2; % this is sqrt(alp^2+1-2.0*alp*gm)
chi=(tp1+tp2);

kap=4*alp^2*(gm^2-1)/chi^4;
[K,E] = ellipke(kap);

T=(8/alp)*((1+S)*K/chi-0.5*chi*E);

V=(d/S^2)*(S*(1+S)*K-0.5*chi^2*E)/((1+S)*K-0.5*chi^2*E);

I=(2/(3*pi))*(chi^3/alp^2)*( (kap-1)*K+(kap+1)*E);

% this is not quite A2 from the paper - it is multiplied by v/c for convenience
A2=0.25*((2*gm-alp)^2/(S+1)-1)*chi/(S^3*gm); % this is not quite A2 from the paper - 

B2=sign(alp)*0.5*((S+2)*(alp-2*gm)+2*gm)/(S^3*chi);

Tc01=-2*((1+S^3)/(chi*S^3))*K+(chi/S^4)*E+abs(alp)*B2*(2*K-(1+S)*E/S);

if v0 < 1.0E-3
Tc05=(pi*alp^2/8)*A2*((4-3*alp)/(1-alp)^2 +(-31*alp^3+88*alp^2-96*alp+64 )*v0^2/(32*(1-alp)^4) );
else
Tc05=alp*A2*(1/v0)^2*(-2*K+(1+S-alp/gm)*E/S);
end

T_2d=(2/alp)*(Tc01+Tc05);
T=T+T_2d*d^2;

I_exp=(2/pi)*(2*A2*gm*E+(B2/abs(alp))*(-4*S*K+chi^2*E)-2*chi/(alp^2*S^2)*(K-E) );
I=I+I_exp*d^2;

else
 
  if d > 0
x1=xx(1);
x_min=xx(2);
x_max=xx(3);
x2=xx(4);
  else
x1=-xx(4);
x_min=-xx(3);
x_max=-xx(2);
x2=-xx(1);
  end

tmp=x1*x2*(x_min+x_max)-x_min*x_max*(x1+x2);
Xa=(x1*x2-x_min*x_max)/tmp;
Ya=(x1+x2-x_min-x_max)/tmp;
r1=Xa-sqrt(Xa^2-Ya);
r2=Xa+sqrt(Xa^2-Ya);
s=sqrt(-(1-r1*x_min)*(1-r1*x_max)/((1-r2*x_min)*(1-r2*x_max)) );
lam=(r2-r1)/sqrt(-(1-r2*x1)*(1-r2*x2)*(1-r1*x_min)*(1-r1*x_max) );
lam1=sqrt((1-r2*x1)*(1-r2*x2)*(1-r2*x_min)*(1-r2*x_max) );

kap=(1-r1*x1)*(1-r1*x2)*(1-r2*x_min)*(1-r2*x_max)/((1-r2*x1)*(1-r2*x2)*(1-r1*x_min)*(1-r1*x_max));
nn=-(r1/r2)^2*(1-r2*x_min)*(1-r2*x_max)/((1-r1*x_min)*(1-r1*x_max) );

[K,E] = ellipke(kap);
Pi=ellipticPi(nn, kap);

R0=r1/r2-1;
VT=-sign(d)*8*lam/(abs(alp)*r1)*(K+R0*Pi);
tmp=R0^2*((nn*E+(kap-nn)*K)/((nn-1)*(kap-nn))+(kap/(kap-nn)-1/(nn-1))*Pi );
T=sign(alp)*4*lam*(2*gm*K/alp+2*abs(d)*(K+R0*Pi)/(r1*alp)+(K+2*R0*Pi+tmp)/r1^2);
V=VT/T;

f1=3*(kap-1)^2*(nn^2-kap)*Pi/((nn-1)*(kap-nn))^2;
f2=3*((kap-1)*K+E)/(nn-1)^2 +((1-kap)*K-(kap+1)*E)/((nn-kap)*(nn-1))+3*kap*E/(nn-kap)^2;
I=(1/(3*pi))*abs(alp)*((r2-r1)*lam1/(s*r2^4))*(f1+f2);
end

end


function dydt = lorentzR(t,r)
global q m B0 E0x ex c
Ex=E0x+ex*r(1);
rel=(q/m)*sqrt(1-(r(3)^2+r(4)^2)/c^2);
dydt=[r(3); r(4); rel*(Ex+r(4)*B0-r(3)*r(3)*Ex/c^2 ); rel*(-r(3)*B0-r(4)*r(3)*Ex/c^2)];
end
function tb_rapid_folds(out)
% Conditional continuation for illustrative q=.30. The historical trend is
% frozen. These branches are not estimates of present-day national dynamics.
here=fileparts(mfilename('fullpath'));
if nargin==0, out=fullfile(here,'results'); end
C=readmatrix(fullfile(out,'climatology.csv'),'NumHeaderLines',1);
opts=odeset('RelTol',2e-11,'AbsTol',1e-13,'MaxStep',1/96);
w=struct('m',.02,'k',.003072,'d',4.24,'p',.05,'q',.30,'c',4.24/.003072,'s',0,'opts',opts);
P=zeros(size(C,1),10);
for h=1:size(C,1)
    w.s=C(h,2)*C(h,3); w.lc=C(h,5);
    [j,r]=fminbnd(@(a) ratio(a,w),.004,.035,optimset('TolX',1e-11));
    o=point(j,w,(0:1024)'/1024);
    lo=point(.99*j,w,[0 1]); hi=point(1.01*j,w,[0 1]);
    assert(abs(o(5)-1)<2e-6 && o(6)<1 && lo(5)>1 && hi(5)<1 && min(lo(2),hi(2))>r)
    P(h,:)=[C(h,1:2) w.s j r o(5:7) lo(5) hi(5)];
end
assert(max(abs(P(C(:,2)==0,5)-.7592688840996))<1e-8)
put(out,'rapid_folds',P,'id abs_theta sigma I0 R_fold multiplier other_modulus return_error left_modulus right_modulus')
disp([min(P(:,5)) max(P(:,5)) max(P(:,8))])
end

function r=ratio(j,w)
o=point(j,w,[0 1]); r=o(2);
end

function val=incidence(j,w,t)
o=point(j,w,t); val=o(4);
end

function [o,z]=point(j,w,t)
% Scaled variables L/(c*j), I/j, I(0)=j. Autonomous positive root as seed.
assert(j>0)
k=w.k; d=w.d; q=w.q; c=w.c;
g=k+w.p*w.m; H=(1-w.p)*d; b=g-j*(g+H+q*d); r=(w.m+k)*d;
l=2*r/(b+sqrt(b^2+4*q*j*(1-j)*r));
u=H/(g+q*l*j)/c;
for it=1:14
    [~,X]=ode45(@(s,x) augmented(s,x,l,j,w),t,[u;1;1;0;0;1;0;0],w.opts);
    e=X(end,1:2)'-[u;1]; M=reshape(X(end,3:6),2,2);
    if norm(e,inf)<5e-13, break; end
    step=[M(:,1)-[1;0],X(end,7:8)']\e;
    u=u-step(1); l=l-step(2);
end
assert(norm(e,inf)<1e-10 && l>0)
z=j*X(:,1:2).*[c 1]; ev=sort(abs(eig(M)),'descend');
m=min([z 1-sum(z,2)],[],'all'); assert(m>0)
if numel(t)>2, val=d*trapz(t,z(:,2))*1e5; else, val=NaN; end
o=[j l/w.lc l val ev' norm(z(end,:)-z(1,:),inf) m];
end

function y=augmented(t,x,l,j,w)
u=x(1); v=x(2); c=w.c; d=w.d; q=w.q; a=w.m+w.k; b=profile(t,w);
p=w.p; S=1-j*(c*u+v);
L=(1-p)*S-q*j*c*u; I=p*S+q*j*c*u;
dl=[b*v*L/c;b*v*I];
J=[-a-(1-p+q)*l*b*j*v,l*b*(L-(1-p)*j*v)/c;d+(q-p)*l*b*j*c*v,-d+l*b*(I-p*j*v)];
y=[[-a*u; d*(u-v)]+l*dl; reshape(J*reshape(x(3:6),2,2),4,1); J*x(7:8)+dl];
end

function put(out,name,A,names)
writetable(array2table(A,'VariableNames',strsplit(names)),fullfile(out,[name '.csv']));
end


function b=profile(t,w)
b=exp(w.s*cos(2*pi*t))/besseli(0,w.s);
end

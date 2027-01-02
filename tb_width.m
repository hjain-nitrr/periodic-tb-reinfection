function tb_width(out)
% Comparison of exact constant-contact and computed periodic folds.
% The reference run must have produced climate_branch.csv and climate_orbits.csv.
here=fileparts(mfilename('fullpath'));
if nargin==0, out=fullfile(here,'results'); end
if ~isfile(fullfile(out,'climate_branch.csv')), tb_climate(out); end
f0=readmatrix(fullfile(out,'climate_fold.csv'),'NumHeaderLines',1);
sig=f0(1); mu=1/70; k=.0002; d=2+mu; q=.015;
opts=odeset('RelTol',2e-12,'AbsTol',2e-14,'MaxStep',1/128);
w=struct('m',mu,'k',k,'d',d,'p',0,'q',q,'c',d/k,'s',0,'opts',opts);
rates=[mu k d 0 q;.02 .003072 4.24 .05 .30];
aut=[]; rows=[]; coeff=[];
for h=1:2
    a=rates(h,:); g=a(2)+a(4)*a(1); H=(1-a(4))*a(3); l0=(a(1)+a(2))*a(3)/g;
    qc0=(g+g*g/H)/a(1); m=a(5)-qc0;
    v=H*a(1)*m/g^2; x=g*v/((sqrt(1+v)+1)*a(5));
    lf=a(3)+x+H*(a(1)+x)/(g+a(5)*x);
    width=(sqrt(1+v)-1)^2*g/(a(5)*l0);
    assert(abs(lf/l0-1+width)<1e-12)
    aut=[aut;h l0 qc0 g^2/(H*a(1)) v x/lf lf/l0 width H^2*a(1)^2*m^2/(4*g^3*qc0*l0)]; %#ok<AGROW>
end
put(out,'constant_fold',aut,'example lambda_star qc m_scale scaled_m I_fold R_fold width leading')
for s=[0 sig]
    w.s=s; w.q=q;
    [w.lc,qc,D,K,C,E,z0,qhalf,err]=jet(w,2048);
    [~,q2,D2,K2,C2,E2]=jet(w,1024);
    assert(max(abs([qc D K C E]./[q2 D2 K2 C2 E2]-1))<1e-6)
    assert(C<0 && E>0 && err<1e-7)
    if s==0
        assert(abs(C/(-D*qc*w.lc^2/k)-1)<1e-6)
        assert(abs(qc-aut(1,3))<1e-10)
    end
    coeff=[coeff;s w.lc qc qhalf (qhalf-qc)/qc D K C E err]; %#ok<AGROW>
    for m=[1e-6 1e-5 1e-4 3e-4 q-qc]
        w.q=qc+m;
        % Minimise on the log prevalence scale to resolve small folds.
        [y,rf]=fminbnd(@(y) ratio(exp(y),w),log(1e-10),log(.009),optimset('TolX',2e-9));
        j=exp(y); [o,sol]=point(j,w,[0 1]);
        amp=z0'*(sol(1,:)'./[w.c;1]);
        lead=-(K*m)^2/(4*D*C*w.lc);
        am=(K*m/(-C))/(1+sqrt(1-E*K*m/(C*D)));
        mixed=(K*m*am+C*am^2)/(w.lc*(D+E*am));
        assert(abs(o(5)-1)<5e-6 && abs(rf-o(2))<1e-9)
        if s==0
            exact=(sqrt(1+d*mu*m/k^2)-1)^2*k/(w.q*w.lc);
            assert(abs(exact-(1-rf))<1e-9)
        end
        rows=[rows;s w.q m j amp 1-rf lead mixed am o(5) o(7)]; %#ok<AGROW>
    end
end
assert(abs(1-rows(end,6)-f0(6))<1e-9)
put(out,'fold_widths',rows,'sigma q m I0 a width leading mixed mixed_a multiplier residual')
put(out,'fold_coefficients',coeff,'sigma lambda_star qc qc_half fractional_window D K C E mode_error')
disp(coeff); disp(rows)
br=readmatrix(fullfile(out,'climate_branch.csv'),'NumHeaderLines',1);
z=readmatrix(fullfile(out,'climate_orbits.csv'),'NumHeaderLines',1);
j=br(:,1); b=k-j*(k+d+q*d); c=(mu+k)*d;
l=2*c./(b+sqrt(b.^2+4*q*j.*(1-j)*c)); r=l/aut(1,2);
put(out,'constant_branch',[j r],'I0 R')
w.q=q;
[~,tail]=ode45(@(t,x) field(t,x,.945*w.lc,w),[0 7 50 100 200 400],[.95;.012],opts);
put(out,'tail',[[0;7;50;100;200;400] tail],'year L_high I_high')
fprintf('Local time scales %g and %g years\n',1/log(f0(9)),-1/log(f0(12)))
blue=[.03 .22 .68]; red=[.78 .09 .08]; gray=[.18 .18 .18];
f=makefig(); panel(1)
ii=br(:,1)>=f0(5); jj=br(:,1)<=f0(5);
plot(br(ii,2),1e5*j(ii),'Color',blue)
plot(br(jj,2),1e5*j(jj),'--','Color',red)
plot(r,j*1e5,':','Color',gray,'LineWidth',1.6)
plot([.93 1],[0 0],'k-'); plot([1 1.01],[0 0],'k--')
plot(f0(6),f0(5)*1e5,'ks','MarkerFaceColor','w')
plot([.945 .945],[0 f0(11)*1e5],':k')
plot(.945,f0(8)*1e5,'o','Color',red,'MarkerFaceColor','w');
plot(.945,f0(11)*1e5,'o','Color',blue,'MarkerFaceColor',blue);
xlim([.935 1.005]); xticks([.94 .96 .98 1]); ylim([-35 1550])
xlabel({'Invasion ratio','(a)'}); ylabel('{\itI}(0) per 100 000');
legend('Periodic, stable','Periodic, saddle','Constant contact','Location','northeast','FontSize',10,'Box','off');
panel(2)
plot(z(:,1),z(:,7)*1e5,'Color',blue)
root=fzero(@(x) autoR(x,w)-.945,[aut(1,6) .02]);
yline(root*1e5,':','Color',gray,'LineWidth',1.5);
ylim([970 1170]); xlim([0 2500]); xticks(0:500:2500);
xlabel({'Time (days)','(b)'}); ylabel('{\itI}({\itt}) per 100 000');
savefigs(f,out,'Temp8')
end

function r=autoR(j,w)
k=w.k; d=w.d; q=w.q; b=k-j*(k+d+q*d); c=(w.m+k)*d;
r=2*k/(b+sqrt(b*b+4*q*j*(1-j)*c));
end

function [lc,qc,D,K,C,E,z0,qhalf,err]=jet(w,n)
t=(0:n)'/n;
[lc,qc,~,wt,err]=modes(w,t);
[~,M]=growth(lc,w,t);
v0=[M(1,2)/(1-M(1,1));1]; z0=[1;(1-M(1,1))/M(2,1)];
z0=z0/(z0'*v0); P=v0*z0'; I=eye(2);
qhalf=wt.N/trapz(t,profile(t-.5,w).*wt.W);
% Work in the coordinates (L/c,I). v,z,u and r denote the scaled modes,
% quadratic state response and mixed derivative of the solved trajectory.
rhs=@(t,y) jets(t,y,w,lc,qc);
[~,X]=ode45(rhs,[0 1],[v0;z0;zeros(8,1)],w.opts);
initial=(I-M+P)\((I-P)*reshape(X(end,5:8),2,2));
[~,X]=ode45(rhs,t,[v0;z0;initial(:);zeros(4,1)],w.opts);
D=X(end,9); K=X(end,10); C=X(end,11); E=X(end,12);
assert(abs(K-lc*trapz(t,wt.b.*wt.W))<1e-7)
err=max([err norm(X(end,1:4)-X(1,1:4),inf) norm(X(end,5:6)-X(1,5:6),inf)/max(1,norm(initial(:,1),inf))]);
end

function f=jets(t,y,w,l,q)
b=profile(t,w); c=w.c; d=w.d;
Al=[0 b/c;0 0]; A=[-w.m-w.k 0;d -d]+l*Al;
v=y(1:2); z=y(3:4); u=y(5:6); r=y(7:8);
Q=l*b*[-(1+q)*v(1)*v(2)-v(2)^2/c;q*c*v(1)*v(2)];
J=l*b*[-(1+q)*v(2) -(1+q)*v(1)-2*v(2)/c;q*c*v(2) q*c*v(1)];
f=[A*v;-A'*z;A*u+Q;A*r+Al*v;z'*Al*v; ...
    l*b*v(1)*v(2)*(c*z(2)-z(1));z'*J*u;z'*(Al*u+Q/l+J*r)];
end

function b=profile(t,w)
b=exp(w.s*cos(2*pi*t))/besseli(0,w.s);
end

function dx=field(t,x,l,w)
L=x(1); I=x(2); f=l*profile(t,w)*I;
dx=[(1-w.p)*f*(1-L-I)-(w.m+w.k)*L-w.q*f*L;...
    w.k*L+w.p*f*(1-L-I)+w.q*f*L-w.d*I];
end

function [lc,qc,B,wt,err]=modes(w,t)
guess=(w.m+w.k)*w.d/(w.k+w.p*w.m);
lc=fzero(@(l) growth(l,w),[.6 1.6]*guess);
[~,M,U]=growth(lc,w,t);
% Similarity transform (L/c,I) keeps the two critical coordinates comparable.
v0=[M(1,2)/(1-M(1,1));1]; z0=[1;(1-M(1,1))/M(2,1)];
z0=z0/(z0'*v0);
V=zeros(numel(t),2); Z=V; detErr=0;
for j=1:numel(t)
    F=reshape(U(j,:),2,2);
    V(j,:)=(F*v0)'; Z(j,:)=(F'\z0)';
    if j>1, detErr=max(detErr,abs(det(F)-exp(-(w.m+w.k+w.d)*t(j)+...
        w.p*lc*trapz(t(1:j),profile(t(1:j),w))))); end
end
V(:,1)=V(:,1)*w.c; Z(:,1)=Z(:,1)/w.c;
err=max([abs(V(end,:)./V(1,:)-1),abs(Z(end,:)./Z(1,:)-1),abs(sum(V.*Z,2)'-1)]);
assert(all(V(:)>0) && all(Z(:)>0) && detErr<1e-5)
wt.b=profile(t,w);
wt.N=trapz(t,wt.b.*((1-w.p)*Z(:,1)+w.p*Z(:,2)).*V(:,2).*sum(V,2));
wt.W=(Z(:,2)-Z(:,1)).*V(:,1).*V(:,2);
H=trapz(t,wt.W.*wt.b);
assert(H>0)
qc=wt.N/H; B=lc*(w.q*H-wt.N);
end

function [a,F,U]=growth(l,w,t)
if nargin<3, t=[0 1]; end
A=@(s) [-(w.m+w.k),(1-w.p)*l*profile(s,w)/w.c; w.d,w.p*l*profile(s,w)-w.d];
[~,U]=ode45(@(s,x) reshape(A(s)*reshape(x,2,2),4,1),t,[1;0;0;1],w.opts);
F=reshape(U(end,:),2,2); a=max(abs(eig(F)))-1;
end

function r=ratio(j,w)
o=point(j,w,[0 1]); r=o(2);
end

function val=incidence(j,w,t)
o=point(j,w,t); val=o(4);
end

function [o,z]=point(j,w,t)
% Scaled variables L/(c*j), I/j, I(0)=j. Autonomous positive root as seed.
assert(w.p==0 && j>0)
k=w.k; d=w.d; q=w.q; c=w.c;
b=k-j*(k+d+q*d); r=(w.m+k)*d;
l=2*r/(b+sqrt(b^2+4*q*j*(1-j)*r));
u=k/(k+q*l*j);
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
s=1-j*((1+q)*c*u+v);
dl=[b*v*s/c; q*b*j*c*u*v];
J=[-a-(1+q)*l*b*j*v,l*b*(s-j*v)/c; d+q*l*b*j*c*v,-d+q*l*b*j*c*u];
y=[[-a*u; d*(u-v)]+l*dl; reshape(J*reshape(x(3:6),2,2),4,1); J*x(7:8)+dl];
end

function put(out,name,A,names)
writetable(array2table(A,'VariableNames',strsplit(names)),fullfile(out,[name '.csv']));
end


function f=makefig()
f=figure('Visible','off','Color','w','Units','inches','Position',[.5 .5 8.4 3.55],...
    'PaperUnits','inches','PaperPosition',[0 0 8.4 3.55],'PaperSize',[8.4 3.55],...
    'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman',...
    'DefaultAxesFontSize',13,'DefaultLineLineWidth',1.45,'DefaultAxesLineWidth',.85);
end

function panel(j)
ax=axes('Position',[.103+.493*(j-1) .25 .385 .69],'Box','on','TickDir','in',...
    'XColor','k','YColor','k','LabelFontSizeMultiplier',1);
hold(ax,'on')
end

function savefigs(f,out,name)
print(f,fullfile(out,[name '_vector.eps']),'-depsc','-vector','-r300');
print(f,fullfile(out,[name '.pdf']),'-dpdf','-vector','-r300');
print(f,fullfile(out,[name '.png']),'-dpng','-r300');
% Fixed 300 dpi EPS from the lossless MATLAB rendering. This retains the
% system typeface even when PostScript substitutes a built-in Times font.
rgb=imread(fullfile(out,[name '.png']));
[h,w,channels]=size(rgb); assert(channels==3)
sx=w*72/300; sy=h*72/300;
fid=fopen(fullfile(out,[name '.eps']),'w');
assert(fid>0)
fprintf(fid,'%%!PS-Adobe-3.0 EPSF-3.0\n%%%%BoundingBox: 0 0 %d %d\n',ceil(sx),ceil(sy));
fprintf(fid,'%%%%HiResBoundingBox: 0 0 %.5f %.5f\n%%%%EndComments\ngsave\n',sx,sy);
fprintf(fid,'%.5f %.5f scale\n%d %d 8 [%d 0 0 -%d 0 %d]\n',sx,sy,w,h,w,h,h);
fprintf(fid,'/picstr %d string def\n{currentfile picstr readhexstring pop} false 3 colorimage\n',w*3);
bytes=permute(rgb,[3 2 1]); lines=reshape(bytes,60,[]);
fprintf(fid,[repmat('%02X',1,60) '\n'],lines);
fprintf(fid,'grestore\nshowpage\n%%%%EOF\n');
fclose(fid);
close(f)
end

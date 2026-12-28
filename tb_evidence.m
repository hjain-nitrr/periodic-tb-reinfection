function tb_evidence(out)
% TB_EVIDENCE  Seasonal TB model, phase experiment and incidence examples.
% MATLAB R2024b, no optional toolboxes. Run tb_evidence from this directory.
% State fractions, years. See README.md for sources and limitations.
here=fileparts(mfilename('fullpath'));
if nargin==0, out=fullfile(here,'results'); end
if ~exist(out,'dir'), mkdir(out); end
dat=readmatrix(fullfile(here,'five_countries.csv'),'NumHeaderLines',1);
assert(isequal(dat(:,1),(2000:2024)') && size(dat,2)==6 && all(isfinite(dat(:))))
% Columns of the rate array: mu, k, gamma, q (the latter is a proxy).
rates=[.02,.003072,4+.22,.05*.21; 1/70,.0002,2,.05*.25];
for level=1:2
    tol=10^(-7-2*level);
    opts=odeset('RelTol',tol,'AbsTol',tol*.01,'MaxStep',1/(32*level));
    n=512*level; t=(0:n)'/n;
    for r=1:2
        [mu,k,g,q]=deal(rates(r,1),rates(r,2),rates(r,3),rates(r,4));
        for p=[0,.05]
            w=struct('m',mu,'k',k,'d',mu+g,'p',p,'q',q,'c',(mu+g)/k,...
                's',log(1.3),'opts',opts);
            [lc,qc,B,wt,err]=modes(w,t);
            krow=2*(r-1)+1+(p>0);
            rows(krow,:)=[r p lc qc B err]; %#ok<AGROW>
            if r==1 && p==0
                phase=(0:180)*2*pi/180;
                q0=k*(w.d+k)/(mu*w.d);
                h=exp(w.s*cos(2*pi*t-phase))/besseli(0,w.s);
                curve=[phase'/(2*pi)*12,(wt.N./trapz(t,h.*wt.W))', ...
                    lc*(q0*trapz(t,h.*wt.W)-wt.N)'];
                weights=[t wt.b wt.W/trapz(t,wt.W)];
                test=w; test.s=0;
                [la,qa]=modes(test,t);
                assert(abs(la/((mu+k)*w.d/k)-1)<1e-8 && abs(qa/q0-1)<1e-8)
            elseif r==1 && p>0
                % Direct integration until near the attracting annual orbit.
                lam=35*besseli(0,w.s);
                [~,y]=ode45(@(s,x) field(s,x,lam,w),[0 1400],[.3;.001],opts);
                x0=y(end,:)';
                [ts,ys]=ode45(@(s,x) field(s,x,lam,w),(0:2500)'/365,x0,opts);
                closeT=norm(ys(366,:)-ys(1,:),inf);
                waveT=[ts*365 ys];
                tstats=[lam lam/lc min(ys(:,2)) max(ys(:,2)) closeT];
                assert(closeT<1e-10 && min(ys(:))>0 && max(sum(ys,2))<1)
            elseif r==2 && p==0
                G=w; G.q=.015; G.lc=lc;
                assert(q<qc && qc<G.q)
            end
        end
    end
    % Positive points are computed with a prescribed I(0), including at folds.
    [jf,rf]=fminbnd(@(a) ratio(a,G),.0005,.007,optimset('TolX',1e-11));
    target=.945;
    assert(rf<target)
    cross=@(a) ratio(a,G)-target;
    jl=fzero(cross,[1e-7 jf]); ju=fzero(cross,[jf .025]);
    [low,zl]=point(jl,G,t); [high,zu]=point(ju,G,t);
    assert(low(5)>1 && low(6)<1 && high(5)<1)
    [~,y]=ode45(@(s,x) field(s,x,G.lc*target,G),(0:2500)'/365,zu(1,:)',opts);
    [~,yl]=ode45(@(s,x) field(s,x,G.lc*target,G),(0:2500)'/365,zl(1,:)',opts);
    assert(max(abs(y(1:365:end,:)-zu(1,:)),[],'all')<1e-7)
    assert(max(abs(yl(1:365:end,:)-zl(1,:)),[],'all')<1e-7)
    waveG=[(0:2500)' yl y];
    % Additional initial states for numerical checks of the two attracting regimes.
    xlo=[.02;.0001]; xhi=[.95;.012];
    [years,lo]=ode45(@(s,x) field(s,x,G.lc*target,G),0:1:8000,xlo,opts);
    [~,hi]=ode45(@(s,x) field(s,x,G.lc*target,G),0:1:8000,xhi,opts);
    decay=[years lo hi];
    [~,lt]=ode45(@(s,x) field(s,x,G.lc*target,G),(0:2500)'/365,xlo,opts);
    [~,ht]=ode45(@(s,x) field(s,x,G.lc*target,G),(0:2500)'/365,xhi,opts);
    early=[(0:2500)' lt ht];
    assert(norm(lo(end,:),inf)<1e-4 && norm(hi(end,:)-zu(1,:),inf)<1e-8)
    % One independent mean-matching exercise per country and q.
    pairs=zeros(10,9);
    for c=1:5
        for u=1:2
            X=G;
            if u==1, X.q=.0125; end
            goal=dat(end,c+1);
            a=fzero(@(j) incidence(j,X,t)-goal,[1e-6 .006]);
            o=point(a,X,t);
            pairs(2*c-2+u,:)=[c goal X.q o(1:6)];
            assert(abs(o(4)-goal)<1e-5)
        end
    end
    stats=[rows(:,3:5); jf rf ju; jl low(5) high(5); tstats(2:4);...
           pairs(:,[4 5 7]);curve([1 91],2:3) zeros(2,1)];
    if level==1, coarse=stats; end
end
refine=max(abs(stats-coarse)./max(1e-8,abs(stats)),[],'all');
assert(refine<1e-5 && max(rows(:,6))<1e-7)
grid=unique([logspace(-8,-3,46),linspace(.001,.015,95),jf,jl,ju]);
branch=zeros(numel(grid),8);
for s=1:numel(grid), branch(s,:)=point(grid(s),G,t); end
assert(max(branch(:,7))<1e-8 && min(branch(:,8))>0)
checks=[jf rf target jl ju low(5) high(5) refine max(branch(:,7))];
put(out,'thresholds',rows,'set p lambda_star q_c B mode_check');
put(out,'timing',curve,'lag_months q_c B');
put(out,'weights',weights,'year b W_over_mean');
put(out,'waves_T',waveT,'day L I');
put(out,'returns',decay,'year L_lower I_lower L_upper I_upper');
put(out,'initial',early,'day L_lower I_lower L_upper I_upper');
put(out,'waves_G',waveG,'day L_saddle I_saddle L_stable I_stable');
put(out,'branch',branch,'I0 R lambda annual_per100k rho other_modulus return_error min_SLI');
put(out,'pairs',pairs,'country annual_target q I0 R lambda annual_per100k rho other_modulus');
put(out,'checks',checks,'I0_fold R_fold R_test I0_low I0_high rho_low rho_high max_relative_change max_return_error');
put(out,'scenario_T',tstats,'lambda R min_I max_I return_error');
format long g
disp(rows); disp(checks); disp(tstats); disp(pairs); disp(curve([1 91],:))
figures(out,dat,weights,curve,branch,jf,rf,target,low,high,waveT,waveG,pairs,early);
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

function figures(out,data,wt,curve,branch,jf,rf,target,low,high,T,G,pairs,early)
blue=[.03 .22 .68]; red=[.78 .09 .08]; black=[.12 .12 .12];
f=makefig();
panel(1); plot(12*wt(:,1),wt(:,2),'Color',blue);
plot(12*wt(:,1),wt(:,3),'--','Color',red);
xlim([0 12]); xticks(0:3:12); ylabel('Relative value');
ylim([.7 1.52]); yticks(.7:.2:1.5);
legend('Primary exposure','Reinfection weight','Location','north','Box','off','FontSize',11)
xlabel({'Time (months)','(a)'});
panel(2); plot(curve(:,1),curve(:,3),'Color',blue);
yline(0,'k:'); xlim([0 12]); xticks(0:3:12);
xlabel({'Delay in reinfection (months)','(b)'}); ylabel('Branch coefficient, B');
savefigs(f,out,'Fig1');
f=makefig();
panel(1);
idx=branch(:,1)<=jf;
plot(branch(~idx | branch(:,1)==jf,2),1e5*branch(~idx | branch(:,1)==jf,1),'Color',blue);
plot(branch(idx,2),1e5*branch(idx,1),'--','Color',red);
plot([.935 1],[0 0],'Color',black); plot([1 1.005],[0 0],'--','Color',black);
plot([target target],[0 high(1)*1e5],':','Color',black);
plot(target,high(1)*1e5,'o','MarkerEdgeColor',blue,'MarkerFaceColor',blue);
plot(target,low(1)*1e5,'o','MarkerEdgeColor',red,'MarkerFaceColor','w');
plot(rf,jf*1e5,'ks','MarkerFaceColor','w');
xlim([.935 1.005]); xticks([.94 .96 .98 1]); ylim([-35 1550]);
xlabel({'Invasion ratio','(a)'}); ylabel('{\itI}(0) per 100 000');
legend('Stable endemic','Saddle','Location','northeast','Box','off');
panel(2);
plot(G(:,1),G(:,5)*1e5,'Color',blue); plot(G(:,1),G(:,3)*1e5,'--','Color',red);
xlim([0 2500]); xticks(0:500:2500); ylim([0 1300]);
xlabel({'Time (days)','(b)'}); ylabel('{\itI}({\itt}) per 100 000');
savefigs(f,out,'Fig2');
f=makefig();
panel(1); plot(T(:,1),1e5*T(:,3),'Color',blue); xlim([0 2500]); xticks(0:500:2500);
xlabel({'Time (days)','(a)'}); ylabel('{\itI}({\itt}) per 100 000');
panel(2); months=T(1:366,1)*12/365;
force=exp(log(1.3)*cos(2*pi*months/12))/besseli(0,log(1.3));
val=T(1:366,3);
plot(months,100*(force-1),'--','Color',red);
plot(months,100*(val/trapz(months/12,val)-1),'Color',blue);
xlim([0 12]); xticks(0:3:12); xlabel({'Time (months)','(b)'}); ylabel('Deviation from mean (%)');
legend('Transmission','Infectious fraction','Location','north','Box','off');
savefigs(f,out,'Fig3');
f=makefig();
panel(1);
styles={'-','--','-.','-',':'};
colors=[blue;red;black;.08 .47 .28;.49 .22 .6];
for j=1:5
    plot(data(:,1),data(:,j+1),styles{j},'Color',colors(j,:));
end
xlim([2000 2024]); xticks(2000:6:2024); ylim([0 1900]); yticks(0:400:1600)
xlabel({'Year','(a)'}); ylabel('Annual incidence per 100 000');
legend('India','Indonesia','Philippines','South Africa','Brazil','Box','off','Location','north','NumColumns',2,'FontSize',10)
panel(2);
for k=1:2:9
    plot(pairs(k:k+1,5),[k k],'Color',[.6 .6 .6],'LineWidth',.9)
end
xline(1,'k:');
plot(pairs(1:2:end,5),1:2:9,'o','MarkerFaceColor',blue,'Color',blue);
plot(pairs(2:2:end,5),1:2:9,'s','Color',red,'MarkerFaceColor','w');
ylim([0 10]); yticks(1:2:9); yticklabels({'IND','IDN','PHL','ZAF','BRA'});
set(gca,'YDir','reverse'); xlabel({'Invasion ratio','(b)'});
savefigs(f,out,'Fig4');
f=makefig();
panel(1); plot(early(:,1),1e5*early(:,3),'Color',red);
xlim([0 2500]); xticks(0:500:2500); ylim([0 10.5]);
xlabel({'Time (days)','(a)'}); ylabel('{\itI}({\itt}) per 100 000');
panel(2); plot(early(:,1),1e5*early(:,5),'Color',blue);
xlim([0 2500]); xticks(0:500:2500);
xlabel({'Time (days)','(b)'}); ylabel('{\itI}({\itt}) per 100 000');
savefigs(f,out,'Fig5');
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

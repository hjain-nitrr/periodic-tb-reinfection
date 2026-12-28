function tb_climate(out)
% Reproduce the conditional fits and seasonal thresholds with base MATLAB.
% Years are 2010-2024. All observations are aggregate public estimates.
here=fileparts(mfilename('fullpath'));
if nargin==0, out=fullfile(here,'results'); end
if ~exist(out,'dir'), mkdir(out); end
A=readmatrix(fullfile(here,'climate_panel.csv'),'NumHeaderLines',1);
assert(isequal(size(A),[75 15]) && all(isfinite(A(:))))
obs=reshape(A(:,3),15,5);
temp=reshape(A(:,4:15)',180,5);
seas=zeros(12,5);
for j=1:5, seas(:,j)=mean(reshape(temp(:,j),12,15),2); end
tt=temp-mean(temp,1);
% theta in degrees C^{-1}; remaining q values are structural stress tests.
[id,qq,theta]=ndgrid(1:5,[.007 .0105 .015 .03 .05 .075 .10 .125 .15 .175 .19 .20 .203 .204 .21 .22 .25 .30],-.04:.02:.04);
id=id(:)'; qq=qq(:)'; theta=theta(:)'; n=numel(id);
y=obs(:,id); tempX=tt(:,id).*theta;
f=struct('y',y,'q',qq,'w',tempX,'I',y(1,:)/424000,'mask',ones(15,1),'cap',65);
% Simultaneous independent bounded least-squares fits. Initial levels
% use the first rate only as a scale, not as a prevalence measurement.
loss=inf(1,n); par=zeros(3,n); stop=zeros(1,n);
for a=[.06 .35 .72]
    xinit=[log(24)*ones(1,n); zeros(1,n);a*ones(1,n)];
    [x,s,grad]=fitter(f,xinit,42,3);
    pick=s<loss;
    loss(pick)=s(pick); par(:,pick)=x(:,pick); stop(pick)=grad(pick);
end
[par,loss,stop]=fitter(f,par,25,6);
[pred,mn]=simulate(f,par,6); test=simulate(f,par,12);
ref=max(abs(test-pred)./test,[],1);
assert(all(isfinite(loss)) && all(mn>0))
% The annual return map uses a fixed climatology, with the fitted trend frozen.
% Fit a single harmonic to the 12 monthly climatological means.
tau=((1:12)'-.5)/12;
ac=cos(2*pi*tau)'*seas/6; as=sin(2*pi*tau)'*seas/6;
amp=hypot(ac,as); phi=atan2(as,ac)/(2*pi);
opts=odeset('RelTol',1e-11,'AbsTol',1e-13,'MaxStep',1/64);
w=struct('m',.02,'k',.003072,'d',4.24,'p',.05,'q',.0105,'c',4.24/.003072,'s',0,'opts',opts);
lc=zeros(1,n); qc=lc; scale=lc;
crit=zeros(15,6); j=0;
for c=1:5
    for b=[0 .02 .04]
        w.s=amp(c)*b;
        [ls,qstar,~,wt,err]=modes(w,(0:1024)'/1024);
        assert(err<1e-7)
        idx=id==c & abs(abs(theta)-b)<1e-10;
        lc(idx)=ls; qc(idx)=qstar; scale(idx)=besseli(0,w.s);
        j=j+1;
        crit(j,:)=[c b amp(c) phi(c) ls qstar];
    end
end
assert(all(qc>0) && all(lc>0))
R=exp(par(1,:)).*scale./lc;
S=[id' qq' theta' exp(par(1,:))' par(2:3,:)' sqrt(loss'/15) ...
    sqrt(mean((y-pred).^2,1))' lc' qc' R' (qq>qc)' ref' stop'];
put(out,'profiles',S,'id q theta lambda_mid trend L0 rmslog rmse lambda_star qcrit Rmid backward max_rel_refine projected_gradient');
put(out,'climatology',crit,'id abs_theta temperature_amplitude phase_year lambda_star qcrit');
rows=zeros(5,16); curves=[];
for c=1:5
    plausible=id==c & qq<=.015;
    u=best(loss,plausible); b=best(loss,id==c & qq>qc);
    v=best(loss,id==c & qq<qc); z=best(loss,plausible & abs(theta)<1e-10);
    rows(c,:)=[S(u,1:11) S(z,7) S(v,7) S(b,7) S(b,2) S(b,10)];
    curves=[curves; c*ones(15,1) (2010:2024)' obs(:,c) pred(:,[u z v b])]; %#ok<AGROW>
end
put(out,'country_fits',rows,'id q theta lambda_mid trend L0 rmslog rmse lambda_star qcrit Rmid rmslog_no_temperature rmslog_forward rmslog_backward q_stress qcrit_stress');
put(out,'country_series',curves,'id year observed fitted no_temperature best_forward best_backward');
fprintf('Maximum relative integration difference %.5g\n',max(ref))
disp(rows)
% Verify the numerical implications of the contact-profile bounds.
assert(all(amp*.04<.24))
alpha=1/70+.0002; E=1.015; dG=2+1/70;
assert(exp(alpha)<E && exp(.24^2)/(1+.24^2/4)^2 <1.03)
boundlo=(1+.0002/(dG*E))/(alpha/.0002*E^4*1.03-1);
boundhi=(1+.0002*E/dG)/(alpha/.0002/E^3-1);
assert(.0125<boundlo && boundhi<.015)
fprintf('Bounds with set G: %.10f and %.10f\n',boundlo,boundhi)
% Independent checks. 1: hold out 2022-2024, 2: refit with a wider upper
% bound on mid-period contact. Do not use withheld incidence for centering.
checks=[]; val=[];
for scenario=1:2
    F=f;
    if scenario==1
        F.mask(13:15)=0;
        dT=temp-mean(temp(1:144,:),1); F.w=dT(:,id).*theta;
    else
        F.cap=90;
    end
    bestS=inf(1,n); fitted=zeros(3,n);
    for init=[.06 .35 .72]
        seed=[log(24)*ones(1,n);zeros(1,n);init*ones(1,n)];
        [x,s]=fitter(F,seed,42,3);
        pick=s<bestS; bestS(pick)=s(pick); fitted(:,pick)=x(:,pick);
    end
    [fitted,loss2]=fitter(F,fitted,25,6); P=simulate(F,fitted,6);
    assert(min(P,[],'all')>0)
    for c=1:5
        mask=id==c & qq<=.015;
        groups=[mask;mask & abs(theta)<1e-10;id==c & qq<qc;id==c & qq>qc];
        for ig=1:4
            k=best(loss2,groups(ig,:));
            e=log(P(13:15,k)./y(13:15,k));
            checks=[checks;scenario c ig qq(k) theta(k) exp(fitted(1,k)) fitted(2:3,k)' ...
              sqrt(loss2(k)/sum(F.mask)) sqrt(mean(e.^2))]; %#ok<AGROW>
            if scenario==1
                val=[val; c ig P(13:15,k)' y(13:15,k)']; %#ok<AGROW>
            end
        end
    end
end
put(out,'sensitivity',checks,'scenario id group q theta lambda_mid trend L0 rmslog last3log');
put(out,'heldout',val,'id group fitted2022 fitted2023 fitted2024 data2022 data2023 data2024');
% Counterfactual negative temperature response for the Indian harmonic.
% Translate time so the coldest point is t=0. All other parameters set G.
w.m=1/70; w.k=.0002; w.d=2+w.m; w.p=0; w.c=w.d/w.k;
w.s=.04*amp(1); w.q=.015;
[w.lc,qg,bg]=modes(w,(0:1024)'/1024);
assert(bg>0)
% Direction comparison for opposite temperature schedules at fixed invasion.
[~,~,~,wt]=modes(w,(0:1024)'/1024);
t=(0:1024)'/1024; delay=(0:120)/120;
qbar=wt.N/trapz(t,wt.W);
h=exp(w.s*cos(2*pi*(t-delay)))/besseli(0,w.s);
B=w.lc*(qbar*trapz(t,h.*wt.W)-wt.N);
assert(B(1)>0 && B(61)<0)
% The shift acts only on repeat exposure. The aligned mode is unchanged.
f=makefig();
panel(1); plot(t*12,wt.b,'Color',[.03 .22 .68]);
plot(t*12,wt.W/trapz(t,wt.W),'--','Color',[.78 .09 .08]); ylim([.70 1.46])
legend('Contact rate','Reinfection weight','Box','off','FontSize',11,'Location','north')
xlim([0 12]); xticks(0:3:12); xlabel({'Months from peak contact','(a)'}); ylabel('Relative value');
panel(2); plot(12*delay,B,'Color',[.03 .22 .68]); yline(0,':k')
xlim([0 12]); xticks(0:3:12); xlabel({'Delay (months)','(b)'}); ylabel('Branch coefficient');
savefigs(f,out,'Temp6')
put(out,'shift',[12*delay' qbar*ones(numel(B),1) B'],'delay_months qbar B');
[jf,rf]=fminbnd(@(j) ratio(j,w),.0005,.007,optimset('TolX',1e-11));
target=.945; assert(rf<target)
cross=@(j) ratio(j,w)-target;
jl=fzero(cross,[1e-7 jf]); ju=fzero(cross,[jf .025]);
[ol,zl]=point(jl,w,(0:1024)'/1024); [ou,zu]=point(ju,w,(0:1024)'/1024);
assert(ol(5)>1 && ol(6)<1 && ou(5)<1)
grid=unique([logspace(-8,-3,48) linspace(.001,.015,110) jf jl ju]);
br=zeros(numel(grid),8);
for i=1:numel(grid), br(i,:)=point(grid(i),w,(0:1024)'/1024); end
days=(0:2500)';
[~,lo]=ode45(@(s,x) field(s,x,target*w.lc,w),days/365,[.02;.0001],opts);
[~,hi]=ode45(@(s,x) field(s,x,target*w.lc,w),days/365,[.95;.012],opts);
[~,osc]=ode45(@(s,x) field(s,x,target*w.lc,w),days/365,zu(1,:)',opts);
assert(max(abs(osc(1:365:end,:)-zu(1,:)),[],'all')<1e-8)
put(out,'climate_branch',br,'I0 R lambda annual_per100k rho other_modulus return_error min_SLI');
put(out,'climate_orbits',[days lo hi osc],'day L_low I_low L_high I_high L_cycle I_cycle');
put(out,'climate_fold',[w.s w.lc qg bg jf rf target ol(1) ol(5:6) ou(1) ou(5:6) zl(1,1) zu(1,1) min(osc(:,2)) max(osc(:,2)) max(br(:,7))],...
    'sigma lambda_star qc B I_fold R_fold R_test I_low low_m1 low_m2 I_high high_m1 high_m2 L_low L_high min_I max_I residual');
plots(out,curves,S,seas,ac,as,br,lo,hi,osc,jf,rf,ol,ou);
end

function i=best(loss,mask)
list=find(mask); [~,j]=min(loss(list)); i=list(j);
end

function [P,Smin]=simulate(F,X,r)
% Integrate the transient system with classical RK4, accumulating I onsets.
% Temperature is constant within each month. Secular trend varies continuously.
n=size(X,2); L=X(3,:); I=F.I; P=zeros(15,n); Smin=ones(1,n);
h=1/(12*r); ratio=exp(X(2,:)*h/2);
for m=1:180
    yr=ceil(m/12); beta=exp(X(1,:)+X(2,:)*((m-1)/12-7.5)+F.w(m,:));
    for k=1:r
        [a,b,c]=drift(L,I,beta,F.q);
        beta=beta.*ratio;
        [e,g,j]=drift(L+a*h/2,I+b*h/2,beta,F.q);
        [u,v,z]=drift(L+e*h/2,I+g*h/2,beta,F.q);
        beta=beta.*ratio;
        [o,p,q]=drift(L+u*h,I+v*h,beta,F.q);
        L=L+h/6*(a+2*e+2*u+o); I=I+h/6*(b+2*g+2*v+p);
        P(yr,:)=P(yr,:)+h/6*(c+2*j+2*z+q);
    end
    Smin=min(Smin,min(1-L-I,min(L,I)));
end
P=P*1e5;
end

function [x,y,j]=drift(L,I,b,q)
u=b.*I; primary=u.*(1-L-I); secondary=q.*u.*L;
x=.95*primary-.023072*L-secondary;
j=.05*primary+.003072*L+secondary; y=j-4.24*I;
end

function [x,s,grad]=fitter(f,x,N,r)
% Per-series projected damped Gauss-Newton iteration. Rescale trend by 0.1.
n=size(x,2);
D=[1;.1;1]; lo=[log(3);-.08;.001]; hi=[log(f.cap);.08;.85];
u=x./D; damp=.05*ones(1,n);
F=struct('I',repmat(f.I,1,4),'w',repmat(f.w,1,4),'q',repmat(f.q,1,4));
for rep=1:N
    h=1e-5;
    U=[u,u+[h;0;0],u+[0;h;0],u+[0;0;h]];
    resp=reshape(log(max(simulate(F,D.*U,r),1e-12)),15,n,4);
    J=(resp(:,:,2:4)-resp(:,:,1))/h;
    E=(resp(:,:,1)-log(f.y)).*f.mask; J=J.*f.mask; s=sum(E.^2,1);
    V=u; grad=zeros(1,n);
    for j=1:n
        A=reshape(J(:,j,:),15,3); R=A'*A; b=A'*E(:,j);
        H=R+damp(j)*diag(max(diag(R),.01));
        du=-H\b;
        for k=1:3
            blocked=(u(:,j)<=lo./D+1e-9 & du<0) | (u(:,j)>=hi./D-1e-9 & du>0);
            if ~any(blocked), break; end
            H(blocked,:)=0; H(:,blocked)=0; H(blocked,blocked)=eye(sum(blocked));
            b(blocked)=0; du=-H\b;
        end
        V(:,j)=u(:,j)+du;
        grad(j)=norm(u(:,j)-min(hi./D,max(lo./D,u(:,j)-A'*E(:,j))),inf);
    end
    V=min(hi./D,max(lo./D,V));
    [newY,m]=simulate(f,D.*V,r); news=sum(log(max(newY,1e-12)./f.y).^2.*f.mask,1);
    take=news<s & m>0 & isfinite(news);
    u(:,take)=V(:,take);
    damp(take)=max(1e-9,damp(take)*.4); damp(~take)=min(1e8,damp(~take)*5);
end
x=D.*u;
s=sum(log(max(simulate(f,x,r),1e-12)./f.y).^2.*f.mask,1);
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


function plots(out,C,S,M,ac,as,br,lo,hi,osc,jf,rf,ol,ou)
blue=[.03 .22 .68]; red=[.78 .09 .08]; black=[.12 .12 .12];
titles={'India','Indonesia','Philippines','South Africa','Brazil'};
f=makefig(); panel(1)
cols=[blue;red;black;.06 .44 .24;.50 .20 .7]; sty={'-','--','-.','-',':'};
for i=1:5
    plot((1:12)-.5,M(:,i),sty{i},'Color',cols(i,:));
end
xlim([0 12]); ylim([10 32]); xticks([.5 3.5 6.5 9.5]); xticklabels({'Jan','Apr','Jul','Oct'})
xlabel({'Calendar month','(a)'}); ylabel('Temperature (^{\circ}C)');
panel(2); t=linspace(0,1,365)';
for i=1:5
    amp=hypot(ac(i),as(i));
    v=exp(-.04*(ac(i)*cos(2*pi*t)+as(i)*sin(2*pi*t)))/besseli(0,.04*amp);
    plot(12*t,v,sty{i},'Color',cols(i,:));
end
xlim([0 12]); ylim([.7 1.7]); xticks([.5 3.5 6.5 9.5]); xticklabels({'Jan','Apr','Jul','Oct'})
xlabel({'Calendar month','(b)'}); ylabel('Relative contact rate');
legend(titles,'Box','off','Location','north','NumColumns',2,'FontSize',10)
savefigs(f,out,'Temp1');
f=makefig(); set(f,'Position',[.5 .5 8.4 8.85],'PaperPosition',[0 0 8.4 8.85],'PaperSize',[8.4 8.85]);
for i=1:6
    a=axes('Position',[.105+.493*mod(i-1,2),.71-.305*floor((i-1)/2),.375,.22],...
      'FontSize',12,'Box','on','TickDir','in','XColor','k','YColor','k','LabelFontSizeMultiplier',1); hold(a,'on');
    if i<6
        x=C(C(:,1)==i,:);
        plot(x(:,2),x(:,3),'ko','MarkerSize',4,'MarkerFaceColor','w');
        plot(x(:,2),x(:,4),'Color',blue);
        plot(x(:,2),x(:,7),'--','Color',red);
        lim=[min(x(:,[3 4 7]),[],'all') max(x(:,[3 4 7]),[],'all')]; ylim(lim+[-1 1]*diff(lim)*.08);
        title(['(' char('a'+i-1) ') ' titles{i}],'FontWeight','normal')
        xlim([2010 2024]); xticks([2010 2015 2020 2024]); ylabel('Onsets per 100 000'); xlabel('Year');
    else
        plot(nan,nan,'ko','MarkerFaceColor','w'); plot(nan,nan,'Color',blue);
        plot(nan,nan,'--','Color',red); axis off
        legend('WHO estimate','Restricted fit','Backward sensitivity fit','Box','off','Location','west','FontSize',12);
    end
end
savefigs(f,out,'Temp2');
f=makefig(); panel(1)
for i=1:5
    f1=S(S(:,1)==i & S(:,2)>=.15,:); qs=unique(f1(:,2)); yy=qs;
    for j=1:numel(qs), yy(j)=min(f1(f1(:,2)==qs(j),7)); end
    plot(qs,100*(yy-min(yy)),sty{i},'Color',cols(i,:));
end
xline(.203,':k'); xlim([.15 .30]); xlabel({'Reinfection coefficient, {\itq}','(a)'});
ylabel('Excess log error (\times 100)');
panel(2)
for i=1:5
    f1=S(S(:,1)==i & S(:,2)<=.015,:); qs=unique(f1(:,3)); yy=qs;
    for j=1:numel(qs), yy(j)=min(f1(f1(:,3)==qs(j),7)); end
    plot(qs,100*(yy-min(yy)),sty{i},'Color',cols(i,:));
end
xlim([-.04 .04]); xticks(-.04:.02:.04); xlabel({'Temperature slope (^{\circ}C^{-1})','(b)'});
ylabel('Excess log error (\times 100)');
savefigs(f,out,'Temp3');
f=makefig(); panel(1)
plot(br(br(:,1)>=jf,2),1e5*br(br(:,1)>=jf,1),'Color',blue)
plot(br(br(:,1)<=jf,2),1e5*br(br(:,1)<=jf,1),'--','Color',red)
plot([.93 1],[0 0],'k-'); plot([1 1.01],[0 0],'k--'); plot(rf,jf*1e5,'ks','MarkerFaceColor','w');
plot([.945 .945],[0 ou(1)*1e5],':k')
plot(.945,ol(1)*1e5,'o','Color',red,'MarkerFaceColor','w');
plot(.945,ou(1)*1e5,'o','Color',blue,'MarkerFaceColor',blue);
xlim([.935 1.005]); xticks([.94 .96 .98 1]); ylim([-35 1550])
xlabel({'Invasion ratio','(a)'}); ylabel('{\itI}(0) per 100 000');
legend('Stable endemic','Saddle','Location','northeast','Box','off');
panel(2)
plot(0:2500,osc(:,2)*1e5,'Color',blue); ylim([980 1170]); xlim([0 2500]); xticks(0:500:2500);
xlabel({'Time (days)','(b)'}); ylabel('{\itI}({\itt}) per 100 000');
savefigs(f,out,'Temp4')
f=makefig(); panel(1)
plot(0:2500,lo(:,2)*1e5,'Color',red); xlim([0 2500]); xticks(0:500:2500);
xlabel({'Time (days)','(a)'}); ylabel('{\itI}({\itt}) per 100 000');
panel(2)
plot(0:2500,hi(:,2)*1e5,'Color',blue); ylim([1040 1320]); xlim([0 2500]); xticks(0:500:2500);
xlabel({'Time (days)','(b)'}); ylabel('{\itI}({\itt}) per 100 000');
savefigs(f,out,'Temp5')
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

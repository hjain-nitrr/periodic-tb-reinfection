function tb_exposure(out)
% Cross-check 2014 with the latent TB estimates in Houben & Dodd (2016).
% Their mean and quartiles give sensitivity targets, not measured states.
here=fileparts(mfilename('fullpath'));
if nargin==0, out=fullfile(here,'results'); end
if ~isfile(fullfile(out,'profiles.csv')), tb_climate(out); end
S=readmatrix(fullfile(out,'profiles.csv'),'NumHeaderLines',1);
A=readmatrix(fullfile(here,'climate_panel.csv'),'NumHeaderLines',1);
B=readtable(fullfile(here,'ltbi2014.csv'));
assert(isequal(B.id,(1:5)') && size(S,1)==450 && all(A(:,1)==repelem((1:5)',15)))
frac=B{:,3:5}./B.population;
id=S(:,1)'; qq=S(:,2)'; theta=S(:,3)'; qc=S(:,10)'; n=numel(id);
obs=reshape(A(:,3),15,5); y=obs(:,id);
temp=reshape(A(:,4:15)',180,5);
tt=temp-mean(temp,1);
clim=readmatrix(fullfile(out,'climatology.csv'),'NumHeaderLines',1);
for rateSet=1:2
if rateSet==1
    suffix=''; mu=.02; k=.003072; d=4.24; qc=S(:,10)';
else
    suffix='_G'; mu=1/70; k=.0002; d=2+mu;
    w=struct('m',mu,'k',k,'d',d,'p',.05,'q',.0125,'c',d/k,'s',0,...
        'opts',odeset('RelTol',1e-11,'AbsTol',1e-13,'MaxStep',1/64));
    qc=nan(1,n); G=clim;
    for h=1:size(clim,1)
        w.s=clim(h,2)*clim(h,3);
        [ls,qs,~,~,err]=modes(w,(0:1024)'/1024);
        assert(err<1e-7)
        ix=id==clim(h,1) & abs(abs(theta)-clim(h,2))<1e-10;
        G(h,5:6)=[ls qs]; qc(ix)=qs;
    end
    put(out,'climatology_G',G,'id abs_theta temperature_amplitude phase_year lambda_star qcrit');
end
assert(all(isfinite(qc)) && all(qc>.05) && all(qq~=qc))
f=struct('y',[],'q',qq,'w',tt(:,id).*theta,'I',y(1,:)/(1e5*d),'mask',[],'cap',65,...
    'mu',mu,'k',k,'d',d);
weights=[0,1/15,1,1,1]; targets=[1,1,1,2,3];
rows=[]; allrows=[];
for s=0:4
    w=weights(s+1); target=frac(id,targets(s+1))';
    f.y=[y;target]; f.mask=[ones(15,1);sqrt(15*w)];
    par=[log(S(:,4))';S(:,5:6)']; stop=S(:,14)';
    if s>0 || rateSet==2
        loss=inf(1,n);
        for a=[.06 .35 .72]
            init=[log(24)*ones(1,n); zeros(1,n);a*ones(1,n)];
            [x,l]=fitter(f,init,42,3);
            pick=l<loss; loss(pick)=l(pick); par(:,pick)=x(:,pick);
        end
        [par,loss,stop]=fitter(f,par,25,6);
        if rateSet==2
            % Check competing constrained solutions across temperature slopes.
            % The five slopes share the same admissible parameter box.
            for b=[-.04 0 .04]
                seed=par;
                for j=1:n
                    idx=find(id==id(j) & qq==qq(j) & abs(theta-b)<1e-10,1);
                    seed(:,j)=par(:,idx);
                end
                [x,l,g]=fitter(f,seed,35,6);
                pick=l<loss; loss(pick)=l(pick); par(:,pick)=x(:,pick); stop(pick)=g(pick);
            end
            [par,loss,stop]=fitter(f,par,40,6);
        end
    end
    [P,mn]=simulate(f,par,6); test=simulate(f,par,12);
    refine=max(abs(test-P)./test,[],1);
    dataE=sqrt(mean(log(P(1:15,:)./y).^2,1));
    joint=sqrt(dataE.^2+w*log(P(16,:)./target).^2);
    if s==0 && rateSet==1
        assert(max(abs(dataE-S(:,7)'))<1e-8)
    else
        assert(max(abs(joint.^2-loss/15))<1e-8)
    end
    assert(all(mn>0) && all(isfinite(joint)) && all(refine<1e-5))
    U=[s*ones(n,1) id' qq' theta' exp(par(1,:))' par(2:3,:)' P(16,:)' target' ...
        dataE' joint' qc' qc'/.015 stop' refine'];
    allrows=[allrows; U]; %#ok<AGROW>
    for c=1:5
        masks=[id==c & qq<=.015;id==c & qq<qc;id==c & qq>qc;id==c];
        for group=1:4
            k=best(joint,masks(group,:));
            rows=[rows; group U(k,:)]; %#ok<AGROW>
        end
    end
    fprintf('Set %d, scenario %d. Largest relative refinement change %g\n',rateSet,s,max(refine))
end
names='scenario id q theta lambda_mid trend L0 L2014 target rmslog joint qcrit ccrit_at_r030 projected_gradient max_rel_refine';
put(out,['exposure_profiles' suffix],allrows,names);
put(out,['exposure_checks' suffix],rows,['group ' names]);
end
tb_latent_plot(out)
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
        [a,b,c]=drift(L,I,beta,F);
        beta=beta.*ratio;
        [e,g,j]=drift(L+a*h/2,I+b*h/2,beta,F);
        [u,v,z]=drift(L+e*h/2,I+g*h/2,beta,F);
        beta=beta.*ratio;
        [o,p,q]=drift(L+u*h,I+v*h,beta,F);
        L=L+h/6*(a+2*e+2*u+o); I=I+h/6*(b+2*g+2*v+p);
        P(yr,:)=P(yr,:)+h/6*(c+2*j+2*z+q);
    end
    if m==54, Lmid=L; end % July 1, 2014
    Smin=min(Smin,min(1-L-I,min(L,I)));
end
P=P*1e5; P(16,:)=Lmid;
end

function [x,y,j]=drift(L,I,b,F)
u=b.*I; primary=u.*(1-L-I); secondary=F.q.*u.*L;
x=.95*primary-(F.mu+F.k)*L-secondary;
j=.05*primary+F.k*L+secondary; y=j-F.d*I;
end

function [x,s,grad]=fitter(f,x,N,r)
% Per-series projected damped Gauss-Newton iteration. Rescale trend by 0.1.
n=size(x,2);
D=[1;.1;1]; lo=[log(3);-.08;.001]; hi=[log(f.cap);.08;.85];
u=x./D; damp=.05*ones(1,n);
F=struct('mu',f.mu,'k',f.k,'d',f.d,'I',repmat(f.I,1,4),'w',repmat(f.w,1,4),'q',repmat(f.q,1,4));
for rep=1:N
    h=1e-5;
    U=[u,u+[h;0;0],u+[0;h;0],u+[0;0;h]];
    resp=reshape(log(max(simulate(F,D.*U,r),1e-12)),16,n,4);
    J=(resp(:,:,2:4)-resp(:,:,1))/h;
    E=(resp(:,:,1)-log(f.y)).*f.mask; J=J.*f.mask; s=sum(E.^2,1);
    V=u; grad=zeros(1,n);
    for j=1:n
        A=reshape(J(:,j,:),16,3); R=A'*A; b=A'*E(:,j);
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
    [newY,m]=simulate(f,D.*V,r); news=sum(log(max(newY,1e-12)./f.y).^2.*(f.mask.^2),1);
    take=news<s & m>0 & isfinite(news);
    u(:,take)=V(:,take);
    damp(take)=max(1e-9,damp(take)*.4); damp(~take)=min(1e8,damp(~take)*5);
end
x=D.*u;
s=sum(log(max(simulate(f,x,r),1e-12)./f.y).^2.*(f.mask.^2),1);
end

function put(out,name,A,names)
writetable(array2table(A,'VariableNames',strsplit(names)),fullfile(out,[name '.csv']));
end


function b=profile(t,w)
b=exp(w.s*cos(2*pi*t))/besseli(0,w.s);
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

function tb_bounds(out)
% Sensitivity to the observation window, contact bounds and high q.
% Uses base MATLAB. Parameters p=.05, h=b. Each grid point has 25 starts.
here=fileparts(mfilename('fullpath'));
if nargin==0, out=fullfile(here,'results'); end
if ~exist(out,'dir'), mkdir(out); end
A=readmatrix(fullfile(here,'climate_panel.csv'),'NumHeaderLines',1);
obs=reshape(A(:,3),15,5); temp=reshape(A(:,4:15)',180,5);
allrows=[]; selected=[];
% 1-2 wide box, 3 contact cap 90, 4 q extended, 5-6 pre-pandemic,
% 7-8 original box, 9 contact cap alone increased to 1000.
for sc=[1 2 3 4 5 6 7 8 9]
    G=ismember(sc,[2 6 8]); years=15-5*ismember(sc,[5 6]);
    mu=.02; k=.003072; d=4.24;
    if G, mu=1/70; k=.0002; d=2+mu; end
    cap=65; tr=.08; latent=.85; qs=[.007 .0105 .015];
    if sc<=2, cap=1000; tr=.4; latent=.999; end
    if sc==3, cap=90; end
    if sc==4, qs=[.30 .5 .75 1]; end
    if sc==9, cap=1000; end
    [id,q,theta]=ndgrid(1:5,qs,-.04:.02:.04);
    id=id(:)'; q=q(:)'; theta=theta(:)'; n=numel(id);
    y=obs(1:years,id); tx=temp(1:12*years,id); tx=tx-mean(tx,1);
    f=struct('years',years,'y',[y;ones(1,n)],'I',y(1,:)/(1e5*d),'q',q,...
        'w',tx.*theta,'mu',mu,'k',k,'d',d,'mask',[ones(years,1);0],...
        'cap',cap,'trend',tr,'latent',latent);
    rates=[12 24 42 55 65]; if cap>65, rates=[20 45 65 90 min(160,cap)]; end
    if sc==4, rates=[5 10 15 22 32]; end
    lat=[.001 .06 .35 .72 latent];
    [u,v]=ndgrid(1:5,1:5); u=u(:)';v=v(:)';
    startTrend=zeros(1,25); startTrend([2 8 14 20])=.025; startTrend([4 10 11 18])=-.025;
    xx=[log(rates(u));startTrend;lat(v)];
    X=repelem(xx,1,n); idx=repmat(1:n,1,25); F=f;
    F.I=f.I(idx); F.q=f.q(idx); F.w=f.w(:,idx); F.y=f.y(:,idx);
    X(3,:)=min(X(3,:),1-F.I-1e-8);
    [X,loss]=fitter(F,X,42,3);
    [~,ix]=min(reshape(loss,n,25),[],2,'omitnan');
    ix=(1:n)+(ix'-1)*n;
    [par,~,stop]=fitter(f,X(:,ix),55,6);
    [P,mn]=simulate(f,par,6); P2=simulate(f,par,12);
    E=sqrt(mean(log(P(1:years,:)./y).^2,1)); ref=max(abs(P-P2)./P2,[],1);
    assert(all(mn>0 & isfinite(E) & ref<1e-5))
    U=[sc*ones(n,1) id' q' theta' exp(par(1,:))' par(2:3,:)' E' ref' stop'];
    allrows=[allrows;U]; %#ok<AGROW>
    for c=1:5
        i=find(id==c); [~,jj]=min(E(i)); ii=i(jj);
        selected=[selected;U(ii,:)]; %#ok<AGROW>
    end
    names='scenario id q theta beta_mid g L0 rmslog refinement projected_gradient';
    put(out,'bounds_best',selected,names); put(out,'bounds_profiles',allrows,names)
    fprintf('Scenario %d completed, E = ',sc); fprintf('%.6g ',selected(end-4:end,8)); fprintf('\n')
end
end

function [P,Smin]=simulate(F,X,r)
% Integrate the transient system with classical RK4, accumulating I onsets.
% Temperature is constant within each month. Secular trend varies continuously.
n=size(X,2); L=X(3,:); I=F.I; P=zeros(F.years,n); Smin=ones(1,n);
h=1/(12*r); ratio=exp(X(2,:)*h/2);
for m=1:12*F.years
    yr=ceil(m/12); beta=exp(X(1,:)+X(2,:)*((m-1)/12-F.years/2)+F.w(m,:));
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
P=P*1e5; P(F.years+1,:)=Lmid;
end

function [x,y,j]=drift(L,I,b,F)
u=b.*I; primary=u.*(1-L-I); secondary=F.q.*u.*L;
x=.95*primary-(F.mu+F.k)*L-secondary;
j=.05*primary+F.k*L+secondary; y=j-F.d*I;
end

function [x,s,grad]=fitter(f,x,N,r)
% Per-series projected damped Gauss-Newton iteration. Rescale trend by 0.1.
n=size(x,2);
D=[1;.1;1]; lo=[log(3);-f.trend;.001]; hi=[log(f.cap)*ones(1,n);f.trend*ones(1,n);min(f.latent,1-f.I-1e-8)];
u=x./D; damp=.05*ones(1,n);
F=struct('years',f.years,'mu',f.mu,'k',f.k,'d',f.d,'I',repmat(f.I,1,4),'w',repmat(f.w,1,4),'q',repmat(f.q,1,4));
for rep=1:N
    h=1e-5;
    U=[u,u+[h;0;0],u+[0;h;0],u+[0;0;h]];
    resp=reshape(log(max(simulate(F,D.*U,r),1e-12)),f.years+1,n,4);
    J=(resp(:,:,2:4)-resp(:,:,1))/h;
    E=(resp(:,:,1)-log(f.y)).*f.mask; J=J.*f.mask; s=sum(E.^2,1);
    V=u; grad=zeros(1,n);
    for j=1:n
        A=reshape(J(:,j,:),f.years+1,3); R=A'*A; b=A'*E(:,j);
        if any(~isfinite(b)), grad(j)=inf; continue, end
        H=R+damp(j)*diag(max(diag(R),.01));
        du=-H\b;
        for k=1:3
            blocked=(u(:,j)<=lo./D+1e-9 & du<0) | (u(:,j)>=hi(:,j)./D-1e-9 & du>0);
            if ~any(blocked), break; end
            H(blocked,:)=0; H(:,blocked)=0; H(blocked,blocked)=eye(sum(blocked));
            b(blocked)=0; du=-H\b;
        end
        V(:,j)=u(:,j)+du;
        grad(j)=norm(u(:,j)-min(hi(:,j)./D,max(lo./D,u(:,j)-A'*E(:,j))),inf);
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

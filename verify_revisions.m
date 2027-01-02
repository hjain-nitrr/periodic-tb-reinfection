function verify_revisions(out)
% Independent adaptive integrations and algebraic tests for the revision.
here=fileparts(mfilename('fullpath'));
if nargin==0, out=fullfile(here,'results'); end
A=readmatrix(fullfile(here,'climate_panel.csv'),'NumHeaderLines',1);
S=readmatrix(fullfile(out,'bounds_best.csv'),'NumHeaderLines',1);
U=readmatrix(fullfile(out,'bounds_profiles.csv'),'NumHeaderLines',1);
assert(size(S,1)==45 && size(U,1)==700)
err=zeros(size(S,1),2);
opts=odeset('AbsTol',1e-14,'RelTol',2e-11);
for i=1:size(S,1)
    v=S(i,:); sc=v(1); c=v(2); T=15-5*ismember(sc,[5 6]);
    assert(abs(v(8)-min(U(U(:,1)==sc & U(:,2)==c,8)))<1e-12)
    M=A(A(:,1)==c,:); y=M(1:T,3); temp=reshape(M(1:T,4:15)',[],1);
    temp=temp-mean(temp);
    mu=.02; k=.003072; d=4.24;
    if ismember(sc,[2 6 8]), mu=1/70; k=.0002; d=2+mu; end
    % Independently evolve S,I and integrated prevalence. Incidence follows
    % from the balance equation for I; no quadrature of the incidence flow.
    y0=[1-v(7)-y(1)/(1e5*d);y(1)/(1e5*d);0]; Y=zeros(T,1);
    m0=min([y0(1:2);1-sum(y0(1:2))]); start=y0(2);
    for j=1:12*T
        b=@(t) v(5)*exp(v(6)*(t-T/2)+v(4)*temp(j));
        fun=@(t,z) [mu*(1-z(1))+(d-mu)*z(2)-b(t)*z(1)*z(2); ...
            .05*b(t)*z(1)*z(2)+(k+v(3)*b(t)*z(2))*(1-z(1)-z(2))-d*z(2);z(2)];
        [~,sol]=ode45(fun,[(j-1)/12 j/12],y0,opts);
        m0=min(m0,min([sol(:,1:2) 1-sum(sol(:,1:2),2)],[],'all'));
        y0=sol(end,:)';
        if mod(j,12)==0
            Y(j/12)=1e5*(y0(2)-start+d*y0(3)); start=y0(2); y0(3)=0;
        end
    end
    err(i,:)=[abs(sqrt(mean(log(Y./y).^2))-v(8)) m0];
end
assert(max(err(:,1))<1e-6 && min(err(:,2))>0)
writetable(array2table([S(:,1:2) err],'VariableNames',{'scenario','id','ode45_error','min_fraction'}),fullfile(out,'verification.csv'))
fprintf('Largest absolute change in log RMSE: %.4g\n',max(err(:,1)))
B=readmatrix(fullfile(out,'constant_fold.csv'),'NumHeaderLines',1);
for h=1:2
    if h==1, mu=1/70; k=.0002; d=2+mu; p=0; q=.015;
    else, mu=.02; k=.003072; d=4.24; p=.05; q=.30; end
    a=mu+k; g=k+p*mu; H=(1-p)*d;
    for x=[.001 .05 B(h,2)*B(h,6)*B(h,7) .5 1]
        l=d+x+H*(mu+x)/(g+q*x);
        I=x/l; L=H*I/(g+q*x); S=1-I-L;
        assert(norm([(1-p)*x*S-a*L-q*x*L;p*x*S+k*L+q*x*L-d*I])<1e-12)
        J=[-a-(1-p+q)*x (1-p)*l*(S-I)-q*l*L;k+(q-p)*x p*l*(S-I)+q*l*L-d];
        assert(trace(J)<0 && abs(det(J)-x*(g+q*x)*(1+H*(g-q*mu)/(g+q*x)^2))<1e-11)
    end
    s=a+d;
    Z=a*d*((1/d+1/mu)*s-3)/(4*pi^2+s^2);
    fprintf('Set index %d, p=0 timing coefficient %.7g, leading relative width %.7g\n',h,Z,.04*Z)
end
end

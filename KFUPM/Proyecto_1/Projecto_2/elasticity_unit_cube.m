function results = elasticity_unit_cube(N,o)
% Vertex-based elasticity and joint weight recovery on the unit cube.
% MATLAB R2017b; Optimization Toolbox required.
assert(isscalar(N) && isfinite(N) && N==floor(N) && N>=40,'Use an integer N >= 40.');
rng(o.seed,'twister');
if ~exist(o.output,'dir'), mkdir(o.output); end
% Exactly round(0.20*N) boundary vertices, including all eight corners.
% The remaining vertices are strictly inside the cube.
NB=round(0.20*N); NI=N-NB;
X=buildCubePoints(NB,NI);
DT=delaunayTriangulation(X); T=DT.ConnectivityList; X=DT.Points;
assert(size(X,1)==N && numel(unique(T(:)))==N,'Unused mesh vertices.');
B=freeBoundary(DT);
boundaryMask=any(X==0 | X==1,2);
assert(sum(boundaryMask)==NB && numel(unique(B(:)))==NB && ...
    all(boundaryMask(unique(B(:)))),'Boundary vertex count mismatch.');
D=find(X(:,1)==1); F=setdiff((1:N)',D);
BN=B(~all(ismember(B,D),2),:); J=setdiff(unique(BN(:)),D); nA=numel(J);
meshStatistics=table(N,NB,NI,100*NB/N,numel(D),nA,size(T,1),size(B,1), ...
    'VariableNames',{'TotalVertices','BoundaryVertices','InteriorVertices', ...
    'BoundaryPercent','DirichletVertices','NeumannVertices','Tetrahedra','BoundaryFaces'});
disp(meshStatistics);
writetable(meshStatistics,fullfile(o.output,'mesh_statistics.csv'));
fd=reshape(bsxfun(@plus,3*(F'-1),(1:3)'),[],1);
Vg=zeros(N,1); Ag=zeros(N,1); h=0;
for t=1:size(T,1)
    id=T(t,:); Q=X(id,:); v=abs(det(bsxfun(@minus,Q(2:4,:),Q(1,:))))/6;
    assert(v>1e-14,'Degenerate tetrahedron.'); Vg(id)=Vg(id)+v/4;
end
for t=1:size(BN,1)
    id=BN(t,:); Q=X(id,:); a=norm(cross(Q(2,:)-Q(1,:),Q(3,:)-Q(1,:)))/2;
    id=setdiff(id,D); Ag(id)=Ag(id)+a/numel(id);
end
assert(abs(sum(Vg)-1)<1e-10 && abs(sum(Ag)-5)<1e-10,'Geometry check failed.');
q=exp(-o.beta*sum(bsxfun(@minus,X,[0 0 0]).^2,2));
Vc=(1-o.alpha)*Vg+o.alpha*(Vg.*q)/sum(Vg.*q);
Ac=(1-o.alpha)*Ag+5*o.alpha*(Ag.*q)/sum(Ag.*q);
% Local gradient and stiffness contributions. Engineering shear convention.
E=edges(DT); adj=sparse([E(:,1);E(:,2)],[E(:,2);E(:,1)],1,N,N);
h=max(sqrt(sum((X(E(:,1),:)-X(E(:,2),:)).^2,2)));
C=blkdiag(2*eye(3)+ones(3),eye(3)); L=cell(N,1); CK=0;
for j=1:N
    nb=find(adj(j,:)); nb=nb(:); id=[j;nb];
    R=bsxfun(@minus,X(nb,:),X(j,:)); assert(rank(R)==3,'Rank deficient neighborhood.');
    P=pinv(R); P=[-sum(P,2),P];
    S=zeros(6,3*numel(id));
    for a=1:numel(id)
        p=P(:,a); S(:,3*a-2:3*a)=[p(1) 0 0;0 p(2) 0;0 0 p(3);p(2) p(1) 0;p(3) 0 p(1);0 p(3) p(2)];
    end
    ix=reshape(bsxfun(@plus,3*(id'-1),(1:3)'),[],1);
    Kloc=S'*C*S; [~,ir,~]=intersect(ix,fd,'stable');
    CK=max(CK,norm(Kloc(ir,:),2)); L{j}=struct('ix',ix,'K',Kloc,'S',S);
end
H=sparse([ones(1,N),zeros(1,nA);zeros(1,N),ones(1,nA)]); c=[1;5];
Z=null(full(H)); n=N+nA; mmax=max(o.counts);
% Fixed load bank: diverse body forces and nonzero tractions.
loads=cell(mmax+1,2);
for s=1:mmax, [loads{s,1},loads{s,2}]=loadcase(X,s); end
loads{mmax+1,1}=repmat(-.01*[1 1 1],N,1); loads{mmax+1,2}=repmat([0 0 -.1],N,1);
models={'CornerBoth'};
VV={Vc}; AA={Ac};
options=optimoptions('quadprog','Algorithm','interior-point-convex','Display','off','OptimalityTolerance',1e-12,'ConstraintTolerance',1e-10,'MaxIterations',500);
rows=[]; results=struct(); results.meshStatistics=meshStatistics; results.boundaryMask=boundaryMask; results.X=X; results.T=T; results.boundary=B; results.options=o; results.loads=loads;
largefigure('Cell complex and weight distributions',18,7);
f1=gcf;
a1=subplot(1,3,1); tetramesh(T,X,'FaceAlpha',.025,'EdgeColor',[.35 .35 .35]); cubeaxes; title('Cell complex');
a2=subplot(1,3,2); cb2=weightplot(X,Vc,'True volume weights');
a3=subplot(1,3,3); cb3=weightplot(X(J,:),Ac(J),'True surface area weights');
% Use square plotting regions and manually align both colorbars.
set(f1,'ResizeFcn',@(src,evt) alignFirstFigure(src,[a1 a2 a3],[cb2 cb3]));
alignFirstFigure(f1,[a1 a2 a3],[cb2 cb3]);
exportfigure(o.output,'mesh_weights');
for b=1
    V=VV{b}; A=AA{b}; truth=[V;A(J)]; K=assembleK(L,V,N); U=cell(mmax,1); M=cell(mmax,1);
    [~,flag]=chol(K(fd,fd)); assert(flag==0,'Free stiffness is not positive definite.');
    for s=1:mmax
        U{s}=forward(K,V,A,loads{s,1},loads{s,2},fd,N);
        M{s}=equilibrium(L,U{s},loads{s,1},loads{s,2},fd,J,N);
    end
    Utest=forward(K,V,A,loads{end,1},loads{end,2},fd,N);
    maxstrain=0; for s=1:mmax, for j=1:N, maxstrain=max(maxstrain,norm(L{j}.S*U{s}(L{j}.ix))); end; end
    fprintf('%s: maximum engineering strain norm = %.3g\n',models{b},maxstrain);
    if maxstrain>.05, warning('Large strain: reduce all loads for a small-strain study.'); end
    results.model(b).name=models{b}; results.model(b).V=V; results.model(b).A=A; results.model(b).U=U;
    exact=cell(numel(o.counts),1);
    for k=1:numel(o.counts)
        m=o.counts(k); M0=vertcat(M{1:m})/sqrt(m);
        [~,R0]=qr(M0*Z,0); sig=svd(full(R0),'econ');
        sigma=0; if size(M0,1)>=size(Z,2), sigma=min(sig); end
        [~,Rrank]=qr([M0;H],0); d=n-rank(full(Rrank));
        exact{k}=[sigma,d,norm(M0*truth)];
    end
    rng(o.seed+100,'twister');
    for r=1:o.replicates
        G=cell(mmax,1); for s=1:mmax, g=zeros(3*N,1); g(fd)=randn(numel(fd),1); G{s}=g/norm(g); end
        for p=o.noise
            if p==0 && r>1, continue; end
            Q=cell(mmax,1); en=zeros(mmax,1);
            for s=1:mmax
                e=(p/100)*norm(U{s})*G{s}; en(s)=norm(e);
                Q{s}=equilibrium(L,U{s}+e,loads{s,1},loads{s,2},fd,J,N);
            end
            for m=o.counts
                Mh=vertcat(Q{1:m})/sqrt(m);
                k=find(o.counts==m,1); info=exact{k};
                sigma=info(1); d=info(2);
                [~,Rrank]=qr([Mh;H],0); dh=n-rank(full(Rrank));
                Hess=2*(Mh'*Mh); scale=max(norm(Hess,inf),eps);
                tic; [zh,~,exitflag]=quadprog(Hess/scale,zeros(n,1),[],[],H,c,zeros(n,1),[],[],options); elapsed=toc;
                eta=sqrt(mean(en(1:m).^2)); bound=inf; if sigma>0 && d==0 && info(3)<=1e-8*max(norm(Mh,'fro')*norm(truth),eps), bound=2*CK*eta/sigma; end
                maev=NaN; maea=NaN; ev=NaN; ea=NaN; rv=NaN; ra=NaN; ej=NaN; pred=NaN; feas=NaN; res=NaN;
                if ~isempty(zh)
                    feas=max(norm(H*zh-c,inf),max(0,-min(zh))); res=norm(Mh*zh);
                    if exitflag>0 && feas<1e-8
                        maev=mean(abs(zh(1:N)-V)); maea=mean(abs(zh(N+1:end)-A(J)));
                        ev=norm(zh(1:N)-V); ea=norm(zh(N+1:end)-A(J)); rv=ev/norm(V); ra=ea/norm(A); ej=norm(zh-truth);
                        ah=zeros(N,1); ah(J)=zh(N+1:end); Kh=assembleK(L,zh(1:N),N);
                        [~,fl]=chol(Kh(fd,fd)); if fl==0, up=forward(Kh,zh(1:N),ah,loads{end,1},loads{end,2},fd,N); pred=norm(up-Utest)/norm(Utest); end
                        if r==1 && m==mmax && p==0
                            results.recoveredV=zh(1:N); results.recoveredA=ah;
                            largefigure('Noise-free weight recovery',18,12); subplot(2,3,1); weightplot(X,V,'True volume weights'); subplot(2,3,2); weightplot(X,zh(1:N),'Recovered volume weights'); caxis([0 max([V;zh(1:N)])]); subplot(2,3,1); caxis([0 max([V;zh(1:N)])]); subplot(2,3,3); weightplot(X,abs(zh(1:N)-V),'Absolute volume error');
                            subplot(2,3,4); weightplot(X(J,:),A(J),'True surface area weights'); subplot(2,3,5); weightplot(X(J,:),ah(J),'Recovered surface area weights'); caxis([0 max([A;ah])]); subplot(2,3,4); caxis([0 max([A;ah])]); subplot(2,3,6); weightplot(X(J,:),abs(ah(J)-A(J)),'Absolute surface area error');
                            exportfigure(o.output,'recovery_noise_free');
                        end
                    end
                end
                rows(end+1,:)=[b,N,h,m,p,r,eta,ev,ea,rv,ra,ej,d,dh,sigma,CK,bound,exitflag,feas,res,pred,elapsed,info(3),maev,maea];
            end
        end
    end
end
names={'Model','N','h','Experiments','NoisePercent','Replicate','RMSNoise','EV','EA','RelativeV','RelativeA','JointError','NullityExact','NullityMeasured','SigmaMin','CK','StabilityBound','ExitFlag','Feasibility','Residual','PredictionError','Seconds','ExactResidual','MAEVolume','MAESurface'};
R=array2table(rows,'VariableNames',names); results.raw=R; writetable(R,fullfile(o.output,'raw_results.csv'));
summary=[];
for b=1
    largefigure('Noise study',18,8); HV=nan(numel(o.counts),numel(o.noise)); HA=HV;
    for i=1:numel(o.counts), for j=1:numel(o.noise)
        ix=R.Model==b & R.Experiments==o.counts(i) & R.NoisePercent==o.noise(j);
        v=R.MAEVolume(ix); a=R.MAESurface(ix); good=isfinite(v)&isfinite(a);
        if any(good), HV(i,j)=mean(v(good)); HA(i,j)=mean(a(good)); end
        summary(end+1,:)=[b,o.counts(i),o.noise(j),sum(good),sum(ix),HV(i,j),HA(i,j),std(v(good)),std(a(good)),mean(R.RelativeV(ix & isfinite(R.MAEVolume))),mean(R.RelativeA(ix & isfinite(R.MAESurface)))];
    end; end
    subplot(1,2,1); heat(HV,o,'Mean absolute volume weight error'); subplot(1,2,2); heat(HA,o,'Mean absolute surface area weight error');
    exportfigure(o.output,['noise_',models{b}]);
end
results.summary=array2table(summary,'VariableNames',{'Model','Experiments','NoisePercent','Successful','Total','MeanMAEVolume','MeanMAESurface','StdMAEVolume','StdMAESurface','MeanRelativeV','MeanRelativeA'});
writetable(results.summary,fullfile(o.output,'summary.csv')); save(fullfile(o.output,'results.mat'),'results','-v7.3'); disp(results.summary);
end
function X=buildCubePoints(NB,NI)
% Balanced face sampling and greedy maximin placement on each face.
[a,b,c]=ndgrid([0 1]); X=[a(:),b(:),c(:)];
extra=NB-8;
faceCounts=floor(extra/6)*ones(1,6);
faceCounts(1:mod(extra,6))=faceCounts(1:mod(extra,6))+1;
for face=1:6
    dim=ceil(face/2); side=mod(face-1,2); other=setdiff(1:3,dim);
    for j=1:faceCounts(face)
        candidates=zeros(256,3); candidates(:,dim)=side;
        candidates(:,other)=0.01+0.98*rand(256,2);
        X(end+1,:)=farthestCandidate(candidates,X);
    end
end
% Strictly interior points; avoid clustering and exact coplanarity.
for j=1:NI
    candidates=0.01+0.98*rand(256,3);
    X(end+1,:)=farthestCandidate(candidates,X);
end
end
function point=farthestCandidate(C,X)
d=inf(size(C,1),1);
for j=1:size(X,1)
    d=min(d,sum(bsxfun(@minus,C,X(j,:)).^2,2));
end
[~,idx]=max(d); point=C(idx,:);
end
function K=assembleK(L,V,N)
K=sparse(3*N,3*N); for j=1:N, ix=L{j}.ix; K(ix,ix)=K(ix,ix)+V(j)*L{j}.K; end
K=(K+K')/2;
end
function u=forward(K,V,A,f,t,fd,N)
b=reshape((bsxfun(@times,V,f)+bsxfun(@times,A,t))',[],1); u=zeros(3*N,1); u(fd)=K(fd,fd)\b(fd);
assert(norm(K(fd,fd)*u(fd)-b(fd))<=1e-8*max(norm(b(fd)),eps),'Forward equilibrium failed.');
end
function M=equilibrium(L,u,f,t,fd,J,N)
M=sparse(3*N,N+numel(J));
for j=1:N
    ix=L{j}.ix; M(ix,j)=L{j}.K*u(ix); id=3*j-2:3*j; M(id,j)=M(id,j)-f(j,:)';
end
for a=1:numel(J), j=J(a); M(3*j-2:3*j,N+a)=-t(j,:)'; end
M=M(fd,:);
end
function [f,t]=loadcase(X,s)
N=size(X,1); f=zeros(N,3); t=repmat([0 0 -.1],N,1);
switch s
case 1, f(:,1)=.05;
case 2, f(:,2)=-.05;
case 3, f(:,3)=-.05;
case 4, t=repmat([.1 0 0],N,1);
case 5, t=repmat([0 .1 0],N,1);
case 6, f(:,1)=.05*(2*X(:,2)-1); t(:,3)=.1*(1+X(:,1));
case 7, f(:,2)=.05*(2*X(:,3)-1); t=[.1*(1+X(:,2)),zeros(N,2)];
case 8, f(:,3)=.05*(2*X(:,1)-1); t=[zeros(N,1),.1*(1+X(:,3)),zeros(N,1)];
otherwise
    % Distinct spatial load fields, reproducible from the main RNG seed.
    % Smooth Fourier modes provide more than repeated constant loads.
    wave=randn(6,3)*2; phase=2*pi*rand(1,6);
    Phi=sin(bsxfun(@plus,X*wave',phase));
    f=Phi*randn(6,3); t=Phi*randn(6,3);
    f=.05*f/max(sqrt(sum(f.^2,2)));
    t=.10*t/max(sqrt(sum(t.^2,2)));

end
end
function largefigure(name,w,h)
% Maximize the usable screen area without relying on newer WindowState APIs.
scr=get(0,'ScreenSize');
figure('Name',name,'NumberTitle','off','Color','w','Units','pixels', ...
    'OuterPosition',[scr(1) scr(2) scr(3) scr(4)], ...
    'DefaultAxesFontSize',15,'DefaultAxesFontWeight','normal', ...
    'DefaultAxesLineWidth',1.1,'DefaultTextFontSize',15, ...
    'PaperUnits','inches','PaperPosition',[0 0 w h], ...
    'PaperSize',[w h],'PaperPositionMode','manual');
end
function cubeaxes
axis equal; axis([0 1 0 1 0 1]); view(-37.5,25); grid on; box on;
set(gca,'XTick',[0 .5 1],'YTick',[0 .5 1],'ZTick',[0 .5 1]);
xlabel('x'); ylabel('y'); zlabel('z');
end
function cb=weightplot(X,w,ttl)
% Draw small weights first so concentrated weights remain visible.
[w,ix]=sort(w); X=X(ix,:); ms=max(24,min(95,2400/sqrt(size(X,1))));
scatter3(X(:,1),X(:,2),X(:,3),ms,w,'filled'); cubeaxes;
cb=colorbar; set(cb,'FontSize',13); title(ttl,'FontSize',16);
end
function alignFirstFigure(fig,ax,cb)
% Match the colorbar height to the square cube plotting region.
% Recalculate the layout when the figure window is resized.
if ~all(ishandle([ax cb])), return; end
fp=getpixelposition(fig); W=fp(3); H=fp(4);
if W<100 || H<100, return; end
panel=W/3;
side=min(0.72*panel,0.76*H);
y=(H-side)/2;
for k=1:3
    x=(k-1)*panel+0.06*panel;
    set(ax(k),'Units','normalized','Position',[x/W y/H side/W side/H]);
    if k>1
        set(cb(k-1),'Units','normalized','Position', ...
            [(x+side+0.025*panel)/W y/H 0.025*panel/W side/H]);
    end
end
end
function heat(H,o,ttl)
imagesc(H); axis xy; box on; cb=colorbar; set(cb,'FontSize',14);
set(gca,'XTick',1:numel(o.noise),'XTickLabel',cellstr(num2str(o.noise(:))), ...
    'YTick',1:numel(o.counts),'YTickLabel',cellstr(num2str(o.counts(:))), ...
    'FontSize',14,'TickLength',[0 0]);
xlabel('Noise level (%)','FontSize',16); ylabel('Number of experiments','FontSize',16);
title(ttl,'FontSize',17); 
end
function exportfigure(folder,name)
% Preserve an editable MATLAB figure and a large high-resolution PNG.
drawnow; f=gcf; savefig(f,fullfile(folder,[name '.fig']));
print(f,fullfile(folder,[name '.png']),'-dpng','-r300');
end

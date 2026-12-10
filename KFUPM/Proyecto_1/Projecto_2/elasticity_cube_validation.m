function elasticity_cube_validation
% MATLAB R2017b. Requires Optimization Toolbox.
clear; clc; close all; rng(42);
N=input('Total number of vertices [300]: '); if isempty(N), N=300; end
assert(isscalar(N)&&N==floor(N)&&N>=40,'Enter an integer >= 40.');
nb=max(8,round(.2*N)); [x,y,z]=ndgrid([0 1]); P=[x(:),y(:),z(:)];
for j=1:nb-8
 p=.05+.9*rand(1,3); face=mod(j-1,6); p(floor(face/2)+1)=mod(face,2); P=[P;p];
end
P=[P;.02+.96*rand(N-nb,3)]; DT=delaunayTriangulation(P); T=DT.ConnectivityList; E=edges(DT); B=freeBoundary(DT);
D=find(P(:,3)==0); boundary=unique(B(:)); J=setdiff(boundary,D); nA=numel(J); L=N+nA;
free=setdiff((1:3*N)',reshape(bsxfun(@plus,3*D'-2,(0:2)'),[],1));
%% Cell complex information
out='cube_validation_results'; if ~exist(out,'dir'), mkdir(out); end
CellComplexInfo=cell_complex_information(P,T,E,B,D,J,free);
fprintf('\n============================================================\n');
fprintf('CELL COMPLEX INFORMATION\n');
fprintf('============================================================\n');
for k=1:height(CellComplexInfo)
    fprintf('%-42s %12.6g\n',CellComplexInfo.Quantity{k},CellComplexInfo.Value(k));
end
fprintf('============================================================\n\n');
writetable(CellComplexInfo,fullfile(out,'cell_complex_information.csv'));

% Face-area fractions define a fixed effective normal at each Neumann node.
% At edges/corners traction is a face-area-weighted average, not a unit normal.
normal=zeros(N,3); area=zeros(N,1);
for k=1:size(B,1)
 ids=B(k,:); X=P(ids,:); if all(X(:,3)==0), continue; end
 a=cross(X(2,:)-X(1,:),X(3,:)-X(1,:))/2; c=mean(X,1); if dot(a,c-.5)<0, a=-a; end
 ids=setdiff(ids,D); if isempty(ids), error('Neumann facet has no free vertex.'); end
 normal(ids,:)=normal(ids,:)+repmat(a/numel(ids),numel(ids),1); area(ids)=area(ids)+norm(a)/numel(ids);
end
normal(J,:)=bsxfun(@rdivide,normal(J,:),area(J));
% Engineering strain: [exx eyy ezz 2eyz 2exz 2exy].
C=blkdiag(ones(3)+2*eye(3),eye(3)); G=cell(N,1); K=cell(N,1); dofs=cell(N,1);
Adj=sparse([E(:,1);E(:,2)],[E(:,2);E(:,1)],1,N,N);
for j=1:N
 ids=find(Adj(j,:)); ids=ids(:); X=bsxfun(@minus,P(ids,:),P(j,:)); Q=pinv(X); assert(rank(X)==3,'Rank-deficient local gradient.');
 Q=[-sum(Q,2),Q]; ids=[j;ids]; d=reshape(bsxfun(@plus,3*ids'-2,(0:2)'),[],1); dofs{j}=d;
 H=zeros(6,numel(d)); H(1,1:3:end)=Q(1,:); H(2,2:3:end)=Q(2,:); H(3,3:3:end)=Q(3,:);
 H(4,2:3:end)=Q(3,:); H(4,3:3:end)=Q(2,:); H(5,1:3:end)=Q(3,:); H(5,3:3:end)=Q(1,:); H(6,1:3:end)=Q(2,:); H(6,2:3:end)=Q(1,:);
 G{j}=H; K{j}=H'*C*H;
end
% 70 independent random combinations of smooth polynomial modes.
% All modes vanish on z=0; derivatives are evaluated analytically.
[a,b,c]=ndgrid(0:3,0:3,1:4); ex=[a(:),b(:),c(:)]; ex=ex(sum(ex,2)<=5,:); nm=size(ex,1);
U=zeros(3*N,70); F=U; Tr=U; coeff=zeros(nm,3,70);
for s=1:70
 A=randn(nm,3); [u,f,t]=manufactured(P,normal,ex,A); scale=.01/max(sqrt(sum(u.^2,2))); coeff(:,:,s)=scale*A;
 U(:,s)=reshape((scale*u)',[],1); F(:,s)=reshape((scale*f)',[],1); Tr(:,s)=reshape((scale*t)',[],1);
end
order=randperm(70); train=order(1:50); test=order(51:end); sizes=10:10:50; noise=0:10; repeats=5;
% Same noise realization across nested subsets and scaled noise levels.
H=zeros(2,L); H(1,1:N)=1; H(2,N+1:end)=1; target=[1;5]; w0=[ones(N,1)/N;5*ones(nA,1)/nA];
opts=optimoptions('quadprog','Algorithm','interior-point-convex','Display','off');
MAE=nan(5,11,repeats); REL=MAE; RMS=MAE; residual=MAE; nullity=MAE; flags=MAE; forwardRank=MAE; forwardResidual=MAE; weights=nan(L,5,11,repeats); individual=nan(20,5,11,repeats);
for r=1:repeats
 Z=randn(3*N,50); Z(setdiff(1:3*N,free),:)=0;
 for s=1:50, Z(:,s)=Z(:,s)*norm(U(:,train(s)))/norm(Z(:,s)); end
 % Precompute exact and perturbation equilibrium matrices.
 M0=cell(50,1); M1=M0;
 for s=1:50
  k=train(s); M0{s}=equilibrium(U(:,k),F(:,k),Tr(:,k),K,dofs,J,free,N); M1{s}=equilibrium(Z(:,s),zeros(3*N,1),zeros(3*N,1),K,dofs,J,free,N);
 end
 for p=1:numel(noise)
  if p==1 && r>1
   MAE(:,p,r)=MAE(:,p,1); REL(:,p,r)=REL(:,p,1); RMS(:,p,r)=RMS(:,p,1); residual(:,p,r)=residual(:,p,1); nullity(:,p,r)=nullity(:,p,1); flags(:,p,r)=flags(:,p,1); forwardRank(:,p,r)=forwardRank(:,p,1); forwardResidual(:,p,r)=forwardResidual(:,p,1); weights(:,:,p,r)=weights(:,:,p,1); individual(:,:,p,r)=individual(:,:,p,1); continue;
  end
  Q=zeros(L); idx=0;
  for s=1:50
   M=M0{s}+noise(p)/100*M1{s}; Q=Q+full(M'*M);
   if mod(s,10)~=0, continue; end
   idx=idx+1; R=(Q+Q')/(2*s); scale=max(norm(R,'fro'),eps);
   [w,~,flag]=quadprog(2*R/scale,zeros(L,1),[],[],H,target,zeros(L,1),[],w0,opts);
   flags(idx,p,r)=flag; if flag<=0 || isempty(w), error('Inverse solver failed: m=%d, noise=%g, flag=%d',s,noise(p),flag); end
   assert(norm(H*w-target,inf)<1e-6 && min(w)>-1e-7,'Infeasible weights'); weights(:,idx,p,r)=w;
   residual(idx,p,r)=sqrt(max(0,w'*R*w)); ev=eig(R+H'*H); nullity(idx,p,r)=sum(ev<=1e-10*max(ev));
   S=sparse(3*N,3*N); for j=1:N, d=dofs{j}; S(d,d)=S(d,d)+w(j)*K{j}; end
   v=kron(w(1:N),ones(3,1)); aw=zeros(N,1); aw(J)=w(N+1:end); rhs=bsxfun(@times,v,F(:,test))+bsxfun(@times,kron(aw,ones(3,1)),Tr(:,test));
   Sf=full(S(free,free)); [Y,DD]=eig((Sf+Sf')/2); dd=diag(DD); keep=dd>max(size(Sf))*eps(max(abs(dd))); forwardRank(idx,p,r)=sum(keep);
   pred=zeros(3*N,20); pred(free,:)=Y(:,keep)*bsxfun(@rdivide,Y(:,keep)'*rhs(free,:),dd(keep));
   forwardResidual(idx,p,r)=mean(sqrt(sum((Sf*pred(free,:)-rhs(free,:)).^2,1)));
   err=pred-U(:,test); point=sqrt(sum(reshape(err.^2,3,N,20),1)); individual(:,idx,p,r)=reshape(mean(point,2),20,1);
   MAE(idx,p,r)=mean(point(:)); RMS(idx,p,r)=sqrt(mean(point(:).^2)); REL(idx,p,r)=100*mean(sqrt(sum(err.^2,1))./sqrt(sum(U(:,test).^2,1)));
   fprintf('Repeat %d | m=%d | noise=%g%% | MAE=%.4e\n',r,s,noise(p),MAE(idx,p,r));
  end
 end
end
% Figure 1: mesh and noise-free recovered weights, shared scales by row.
fig=figure(1); set(fig,'Color','w','Position',[30 50 1550 760]); W=weights(:,:,1,1); vmax=max(max(W(1:N,:))); amax=max(max(W(N+1:end,:)));
ax=axes('Position',[.015 .32 .15 .38]); tetramesh(T,P,'FaceAlpha',.025,'EdgeAlpha',.22); hold on; scatter3(P(D,1),P(D,2),P(D,3),14,'r','filled'); cubeaxes; title('Cell complex');
annotation(fig,'textbox',[.005 .22 .17 .07],'String','\color{red}\bullet \color{black}Dirichlet vertices (z = 0)','Interpreter','tex','EdgeColor','none','HorizontalAlignment','center','FontSize',10);
for i=1:5
 for row=1:2
  ax=axes('Position',[.18+(i-1)*.15,.55-(row-1)*.45,.14,.35]);
  if row==1, ids=1:N; vals=W(1:N,i); mx=vmax; else, ids=J; vals=W(N+1:end,i); mx=amax; end
  scatter3(P(ids,1),P(ids,2),P(ids,3),28,vals,'filled'); cubeaxes; caxis([0 max(mx,eps)]); title(sprintf('%s: m = %d',char('V'+0*(row-1)),sizes(i))); if row==2, title(sprintf('A: m = %d',sizes(i))); end
  if i==5, pos=get(ax,'Position'); cb=colorbar; set(ax,'Position',pos); set(cb,'Position',[.945,pos(2),.012,pos(4)]); end
 end
end
colormap(parula); print(fig,fullfile(out,'figure1_weights.png'),'-dpng','-r200');
fig=figure(2); set(fig,'Color','w','Position',[100 100 1050 550]); imagesc(noise,sizes,mean(MAE,3)); axis xy; set(gca,'XTick',noise,'YTick',sizes,'FontSize',12); xlabel('Training displacement noise (%)'); ylabel('Number of training solutions'); title('Mean absolute test displacement error'); colorbar;
for i=1:5, for p=1:11, text(noise(p),sizes(i),sprintf('%.2e',mean(MAE(i,p,:))),'HorizontalAlignment','center','FontSize',8,'Color','w','FontWeight','bold'); end, end
print(fig,fullfile(out,'figure2_test_error.png'),'-dpng','-r200');
[mgrid,pgrid]=ndgrid(sizes,noise); avg=mean(MAE,3); sd=std(MAE,0,3); rel=mean(REL,3); rm=mean(RMS,3); rr=mean(residual,3); nr=mean(nullity,3); fr=min(forwardRank,[],3); fres=mean(forwardResidual,3);
Summary=table(mgrid(:),pgrid(:),avg(:),sd(:),rel(:),rm(:),rr(:),nr(:),fr(:),fres(:),'VariableNames',{'TrainingSize','NoisePercent','TestMAE','NoiseRepeatSD','RelativeErrorPercent','TestRMSE','TrainingResidualRMS','MeanNumericalNullity','MinForwardRank','ForwardResidualMean'}); disp(Summary); writetable(Summary,fullfile(out,'summary.csv'));
TestCases=array2table([test(:),reshape(mean(individual(:,:,1,:),4),20,5)],'VariableNames',{'SolutionID','MAE_m10','MAE_m20','MAE_m30','MAE_m40','MAE_m50'}); disp(TestCases); writetable(TestCases,fullfile(out,'noise_free_test_cases.csv'));
writetable(array2table([P,W(1:N,:),expandA(W(N+1:end,:),J,N)],'VariableNames',{'X','Y','Z','V10','V20','V30','V40','V50','A10','A20','A30','A40','A50'}),fullfile(out,'noise_free_weights.csv'));
% Compare recovered weights with globally uniform admissible weights.
% Average squared differences over vertices, then over noise realizations.
DV=bsxfun(@minus,weights(1:N,:,:,:),1/N);
DA=bsxfun(@minus,weights(N+1:end,:,:,:),5/nA);
MSEV=reshape(mean(DV.^2,1),5,11,repeats);
MSEA=reshape(mean(DA.^2,1),5,11,repeats);
meanV=mean(MSEV,3); meanA=mean(MSEA,3);
sdV=std(MSEV,0,3); sdA=std(MSEA,0,3);
WeightErrors=table(mgrid(:),pgrid(:),meanV(:),meanA(:),sdV(:),sdA(:), ...
 'VariableNames',{'TrainingSize','NoisePercent','VolumeMSE','BoundaryMSE','VolumeMSE_SD','BoundaryMSE_SD'});
disp(WeightErrors); writetable(WeightErrors,fullfile(out,'uniform_weight_mse.csv'));
fig=figure(3); set(fig,'Color','w','Position',[50 50 1450 650]);
for k=1:2
 ax=subplot(2,1,k); if k==1, data=meanV; ttl='Volume weights: MSE relative to uniform weights'; else, data=meanA; ttl='Boundary weights: MSE relative to uniform weights'; end
 imagesc(noise,sizes,data); axis xy; colorbar; title(ttl); xlabel('Training displacement noise (%)'); ylabel('Training solutions');
 set(ax,'XTick',noise,'YTick',sizes,'FontSize',11);
 for i=1:5, for j=1:11
  if data(i,j) > (min(data(:))+max(data(:)))/2, tc='k'; else, tc='w'; end
  text(noise(j),sizes(i),sprintf('%.2e',data(i,j)),'HorizontalAlignment','center','Color',tc,'FontSize',9);
 end, end
end
print(fig,fullfile(out,'figure3_uniform_weight_mse.png'),'-dpng','-r200');
UniformWeights=table(P(:,1),P(:,2),P(:,3),ones(N,1)/N,expandA(5*ones(nA,1)/nA,J,N),'VariableNames',{'X','Y','Z','UniformV','UniformA'});
writetable(UniformWeights,fullfile(out,'uniform_weights.csv'));
save(fullfile(out,'results.mat'),'P','T','E','B','D','J','CellComplexInfo','U','F','Tr','coeff','ex','train','test','sizes','noise','repeats','weights','MAE','REL','RMS','residual','nullity','flags','forwardRank','forwardResidual','individual','Summary','TestCases','WeightErrors','UniformWeights','MSEV','MSEA'); fprintf('Results saved in %s\n',out);
end
function A=expandA(w,J,N)
A=zeros(N,size(w,2)); A(J,:)=w;
end
function cubeaxes
axis equal; axis([0 1 0 1 0 1]); view(35,25); grid on; set(gca,'FontSize',9); xlabel('x'); ylabel('y'); zlabel('z');
end
function M=equilibrium(u,f,t,K,dofs,J,free,N)
M=sparse(3*N,N+numel(J));
for j=1:N, d=dofs{j}; M(d,j)=K{j}*u(d); q=3*j-2:3*j; M(q,j)=M(q,j)-f(q); end
for j=1:numel(J), q=3*J(j)-2:3*J(j); M(q,N+j)=-t(q); end
M=M(free,:);
end
function [u,f,t]=manufactured(P,n,ex,A)
u=monomial(P,ex,[0 0 0])*A; N=size(P,1); g=zeros(N,3,3); f=zeros(N,3);
for j=1:3
 d=zeros(1,3); d(j)=1; g(:,:,j)=monomial(P,ex,d)*A; f=f-monomial(P,ex,2*d)*A;
end
% f=-mu*Laplacian(u)-(lambda+mu)*grad(div(u)); lambda=mu=1.
for i=1:3
 for j=1:3
  d=zeros(1,3); d(i)=d(i)+1; d(j)=d(j)+1; f(:,i)=f(:,i)-2*monomial(P,ex,d)*A(:,j);
 end
end
tr=g(:,1,1)+g(:,2,2)+g(:,3,3); t=zeros(N,3);
for i=1:3
 for j=1:3, t(:,i)=t(:,i)+(g(:,i,j)+g(:,j,i)+(i==j)*tr).*n(:,j); end
end
end
function M=monomial(P,ex,d)
M=ones(size(P,1),size(ex,1));
for k=1:3
 a=ex(:,k); factor=ones(size(a)); for j=0:d(k)-1, factor=factor.*(a-j); end
 M=M.*bsxfun(@times,bsxfun(@power,P(:,k),max(a-d(k),0)'),factor');
end
end


function Info=cell_complex_information(P,T,E,B,D,J,free)
% Count unique simplices and classify the geometric boundary.
N=size(P,1);
Faces=unique(sort([T(:,[1 2 3]); T(:,[1 2 4]); ...
    T(:,[1 3 4]); T(:,[2 3 4])],2),'rows');
BE=unique(sort([B(:,[1 2]); B(:,[1 3]); B(:,[2 3])],2),'rows');
BV=unique(B(:));
nE=size(E,1); nF=size(Faces,1); nT=size(T,1);
nBV=numel(BV); nBE=size(BE,1); nBF=size(B,1);
% Boundary edges and faces are Dirichlet if entirely on z=0.
isDface=all(ismember(B,D),2);
isDedge=all(ismember(BE,D),2);
% Geometric measures from tetrahedra and boundary triangles.
a=P(T(:,2),:)-P(T(:,1),:);
b=P(T(:,3),:)-P(T(:,1),:);
c=P(T(:,4),:)-P(T(:,1),:);
vol=abs(sum(a.*cross(b,c,2),2))/6;
a=P(B(:,2),:)-P(B(:,1),:);
b=P(B(:,3),:)-P(B(:,1),:);
faceArea=sqrt(sum(cross(a,b,2).^2,2))/2;
Quantity={ ...
    'Total vertices'; 'Total edges'; 'Total triangular faces'; ...
    'Total tetrahedra'; 'Interior vertices'; 'Interior edges'; ...
    'Interior triangular faces'; 'Boundary vertices'; ...
    'Boundary edges'; 'Boundary triangular faces'; ...
    'Boundary vertices (%)'; 'Dirichlet vertices'; 'Neumann vertices'; ...
    'Dirichlet boundary edges'; 'Other boundary edges'; ...
    'Dirichlet boundary faces'; 'Neumann boundary faces'; ...
    'Euler characteristic (complex)'; 'Euler characteristic (boundary)'; ...
    'Domain volume'; 'Total boundary area'; 'Dirichlet boundary area'; ...
    'Neumann boundary area'; 'Total displacement DOFs'; ...
    'Free displacement DOFs'; 'Constrained displacement DOFs'; ...
    'Unknown volume weights'; 'Unknown boundary weights'; ...
    'Total unknown weights'};
Value=[N; nE; nF; nT; N-nBV; nE-nBE; nF-nBF; nBV; nBE; nBF; ...
    100*nBV/N; numel(D); numel(J); sum(isDedge); sum(~isDedge); ...
    sum(isDface); sum(~isDface); N-nE+nF-nT; nBV-nBE+nBF; ...
    sum(vol); sum(faceArea); sum(faceArea(isDface)); ...
    sum(faceArea(~isDface)); 3*N; numel(free); 3*N-numel(free); ...
    N; numel(J); N+numel(J)];
Info=table(Quantity,Value);
end

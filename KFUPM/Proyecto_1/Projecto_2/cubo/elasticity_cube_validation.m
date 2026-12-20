function elasticity_cube_validation(mode)
% Optional mode: replot existing results without repeating calculations.
if nargin>0
    if ~strcmpi(mode,'replot'), error('Unknown execution mode.'); end
    out=fullfile(pwd,'cube_validation_results_statistics_grid_m30_m50');
    R=load(fullfile(out,'results.mat'));
    assert(isequal(R.sizes,[30,50]),'Saved results use different training sizes. Run experiments again.');
    plot_results(R.P,R.T,R.D,R.J,R.weights(:,:,1,1),R.sizes,R.noise,mean(R.MAE,3),mean(R.REL,3),mean(R.MSEV,3),mean(R.MSEA,3),mean(R.MAPEV,3),mean(R.MAPEA,3),R.CumMean,R.CumVar,R.GroupLabels,out);
    return;
end
% MATLAB R2017b. Requires Optimization Toolbox.
clc; close all; rng(42);
assert(exist('quadprog','file')~=0,'Optimization Toolbox (quadprog) is required.');
Nrequested=input('Total number of vertices [343]: '); if isempty(Nrequested), Nrequested=343; end
assert(isnumeric(Nrequested)&&isreal(Nrequested)&&isscalar(Nrequested)&&isfinite(Nrequested)&&Nrequested==floor(Nrequested)&&Nrequested>=64,'Enter an integer >= 64.');
n=round(Nrequested^(1/3)); N=n^3; h=1/(n-1);
fprintf('Requested N=%d; regular grid %d x %d x %d uses N=%d, h=%.6g\n',Nrequested,n,n,n,N,h);
[x,y,z]=ndgrid(linspace(0,1,n)); P=[x(:),y(:),z(:)];
[i,j,k]=ndgrid(1:n-1,1:n-1,1:n-1); a=i(:)+(j(:)-1)*n+(k(:)-1)*n^2;
steps=[1,n,n^2]; permutations=perms(steps); T=zeros(6*numel(a),4);
for k=1:6
 q=permutations(k,:); ids=(k-1)*numel(a)+(1:numel(a));
 T(ids,:)=[a,a+q(1),a+q(1)+q(2),a+sum(q)];
end
v=P(T(:,2),:)-P(T(:,1),:); w=P(T(:,3),:)-P(T(:,1),:); z=P(T(:,4),:)-P(T(:,1),:);
neg=sum(cross(v,w,2).*z,2)<0; T(neg,[2 3])=T(neg,[3 2]);
DT=triangulation(T,P); E=edges(DT); B=freeBoundary(DT);
assert(size(T,1)==6*(n-1)^3 && size(B,1)==12*(n-1)^2,'Invalid structured mesh.');
D=find(P(:,2)==0); boundary=unique(B(:)); J=setdiff(boundary,D); nA=numel(J); L=N+nA;
free=setdiff((1:3*N)',reshape(bsxfun(@plus,3*D'-2,(0:2)'),[],1));
assert(numel(D)==n^2 && numel(boundary)==N-(n-2)^3 && nA==numel(boundary)-n^2,'Incorrect boundary topology.');
%% Cell complex information
out=fullfile(pwd,'cube_validation_results_statistics_grid_m30_m50'); if ~exist(out,'dir'), mkdir(out); end
logfile=fullfile(out,'graphics_errors.txt'); if exist(logfile,'file'), delete(logfile); end
CellComplexInfo=cell_complex_information(P,T,E,B,D,J,free);
CellComplexInfo=[CellComplexInfo; table({'Requested total vertices';'Grid vertices per side';'Grid spacing'},[Nrequested;n;h],'VariableNames',{'Quantity','Value'})];
fprintf('\n============================================================\n');
fprintf('CELL COMPLEX INFORMATION\n');
fprintf('============================================================\n');
for k=1:height(CellComplexInfo)
    fprintf('%-42s %12.6g\n',CellComplexInfo.Quantity{k},CellComplexInfo.Value(k));
end
fprintf('============================================================\n\n');
writetable(CellComplexInfo,fullfile(out,'cell_complex_information.csv'));

% Area-weighted effective outward normals on the five Neumann faces.
normal=zeros(N,3); area=zeros(N,1);
for k=1:size(B,1)
 ids=B(k,:); X=P(ids,:); if all(X(:,2)==0), continue; end
 a=cross(X(2,:)-X(1,:),X(3,:)-X(1,:))/2;
 if dot(a,mean(X,1)-.5)<0, a=-a; end
 ids=setdiff(ids,D); assert(~isempty(ids),'Neumann face has no free vertex.');
 normal(ids,:)=normal(ids,:)+repmat(a/numel(ids),numel(ids),1); area(ids)=area(ids)+norm(a)/numel(ids);
end
assert(all(area(J)>0) && abs(sum(area)-5)<1e-10,'Incorrect Neumann area.');
v=P(T(:,2),:)-P(T(:,1),:); w=P(T(:,3),:)-P(T(:,1),:); z=P(T(:,4),:)-P(T(:,1),:);
vol=abs(sum(cross(v,w,2).*z,2))/6;
geoV=accumarray(T(:),repmat(vol/4,4,1),[N,1]);
assert(all(vol>0) && all(geoV>0) && abs(sum(geoV)-1)<1e-10,'Incorrect geometric volume.');
geoW=[geoV;area(J)];
GridReference=table((1:N)',P(:,1),P(:,2),P(:,3),ismember((1:N)',D),ismember((1:N)',J),geoV,area,'VariableNames',{'VertexID','X','Y','Z','Dirichlet','Neumann','GeometricDomainVolume','GeometricNeumannArea'});
writetable(GridReference,fullfile(out,'grid_geometric_reference.csv'));
normal(J,:)=bsxfun(@rdivide,normal(J,:),area(J));
% 3D isotropic elasticity: exx, eyy, ezz, 2exy, 2exz, 2eyz.
C=blkdiag(2*eye(3)+ones(3),eye(3)); G=cell(N,1); K=cell(N,1); dofs=cell(N,1);
Adj=sparse([E(:,1);E(:,2)],[E(:,2);E(:,1)],ones(2*size(E,1),1),N,N);
for j=1:N
 ids=find(Adj(j,:)); ids=ids(:); X=bsxfun(@minus,P(ids,:),P(j,:)); Q=pinv(X); assert(rank(X)==3,'Rank-deficient local gradient.');
 Q=[-sum(Q,2),Q]; ids=[j;ids]; d=reshape(bsxfun(@plus,3*ids'-2,(0:2)'),[],1); dofs{j}=d;
 H=zeros(6,numel(d));
 for k=1:3, H(k,k:3:end)=Q(k,:); end
 pairs=[1 2;1 3;2 3];
 for k=1:3, a=pairs(k,1); b=pairs(k,2); H(3+k,a:3:end)=Q(b,:); H(3+k,b:3:end)=Q(a,:); end
 G{j}=H; K{j}=H'*C*H;
 assert(norm(Q*ones(numel(ids),1),inf)<1e-10,'Gradient fails constant reproduction.');
 assert(norm(Q*P(ids,:)-eye(3),inf)<1e-10,'Gradient fails affine reproduction.');
end
% Polynomial fields vanish on y=0; total degree at most five.
[a,b,c]=ndgrid(0:3,1:4,0:3); ex=[a(:),b(:),c(:)]; ex=ex(sum(ex,2)<=5,:); nm=size(ex,1);
U=zeros(3*N,120); F=U; Tr=U; coeff=zeros(nm,3,120);
% Independent log-uniform amplitude factors; no field normalization.
logAmplitudeRange=[-3,3];
amplitude=10.^(logAmplitudeRange(1)+diff(logAmplitudeRange)*rand(120,1));
for s=1:120
 A=amplitude(s)*randn(nm,3); coeff(:,:,s)=A;
 [u,f,t]=manufactured(P,normal,ex,A);
 U(:,s)=reshape(u',[],1); F(:,s)=reshape(f',[],1); Tr(:,s)=reshape(t',[],1);
end
order=randperm(120); train=order(1:50); test=order(101:end); sizes=[30,50]; noise=[0,5,10]; repeats=3;
role=repmat({'Unused'},120,1); role(test)=repmat({'Test'},20,1); role(train)=repmat({'Training'},50,1);
peak=sqrt(sum(reshape(U.^2,3,N,120),1));
PolynomialMagnitudes=table((1:120)',role,amplitude,max(abs(reshape(coeff,[],120)),[],1)',max(reshape(peak,N,120),[],1)',sqrt(sum(U.^2,1))','VariableNames',{'SolutionID','Role','AmplitudeFactor','MaxAbsCoefficient','MaxNodalMagnitude','DisplacementL2'});
disp(PolynomialMagnitudes); writetable(PolynomialMagnitudes,fullfile(out,'polynomial_magnitudes.csv'));
% Same noise realization across nested subsets and scaled noise levels.
H=zeros(2,L); H(1,1:N)=1; H(2,N+1:end)=1; target=[1;5]; w0=[ones(N,1)/N;5*ones(nA,1)/nA];
opts=optimoptions('quadprog','Algorithm','interior-point-convex','Display','off');
MAE=nan(2,numel(noise),repeats); REL=MAE; RMS=MAE; residual=MAE; nullity=MAE; flags=MAE; forwardRank=MAE; forwardResidual=MAE; invCond=MAE; fwdCond=MAE; fwdRelResidual=MAE; minEig=MAE; weights=nan(L,2,numel(noise),repeats); individual=nan(20,2,numel(noise),repeats); individualRel=individual; individualRMSE=individual;
NoiseAuditData=[]; ObjectiveData=[]; GeoData=[]; BaselineData=[]; KKTData=[];
% Independent forward baselines on exactly the same test fields.
[ReferencePrediction,ReferenceTestCases]=reference_predictions(w0,geoW,K,dofs,J,free,N,F,Tr,U,test);
writetable(ReferencePrediction,fullfile(out,'reference_prediction.csv'));
writetable(ReferenceTestCases,fullfile(out,'reference_test_cases.csv'));
disp(ReferencePrediction);
assert(all(all(U(setdiff(1:3*N,free),:)==0)),'Manufactured Dirichlet violation.');
assert(all(sqrt(sum(U.^2,1))>0),'Zero manufactured displacement.');
for r=1:repeats
 Z=randn(3*N,max(sizes)); Z(setdiff(1:3*N,free),:)=0;
 for s=1:max(sizes), Z(:,s)=Z(:,s)*norm(U(:,train(s)))/norm(Z(:,s)); end
 % Precompute exact and perturbation equilibrium matrices.
 M0=cell(max(sizes),1); M1=M0;
 for s=1:max(sizes)
  k=train(s); M0{s}=equilibrium(U(:,k),F(:,k),Tr(:,k),K,dofs,J,free,N); M1{s}=equilibrium(Z(:,s),zeros(3*N,1),zeros(3*N,1),K,dofs,J,free,N);
 end
 for p=1:numel(noise)
  if p==1 && r>1
   invCond(:,p,r)=invCond(:,p,1); fwdCond(:,p,r)=fwdCond(:,p,1); fwdRelResidual(:,p,r)=fwdRelResidual(:,p,1); minEig(:,p,r)=minEig(:,p,1); MAE(:,p,r)=MAE(:,p,1); REL(:,p,r)=REL(:,p,1); RMS(:,p,r)=RMS(:,p,1); residual(:,p,r)=residual(:,p,1); nullity(:,p,r)=nullity(:,p,1); flags(:,p,r)=flags(:,p,1); forwardRank(:,p,r)=forwardRank(:,p,1); forwardResidual(:,p,r)=forwardResidual(:,p,1); weights(:,:,p,r)=weights(:,:,p,1); individual(:,:,p,r)=individual(:,:,p,1); individualRel(:,:,p,r)=individualRel(:,:,p,1); individualRMSE(:,:,p,r)=individualRMSE(:,:,p,1); continue;
  end
  Q=zeros(L); idx=0;
  for s=1:max(sizes)
   M=M0{s}+noise(p)/100*M1{s}; Q=Q+full(M'*M);
   if ~ismember(s,sizes), continue; end
   idx=idx+1;
   exactNorm=sqrt(sum(U(:,train(1:s)).^2,1));
   perturbNorm=(noise(p)/100)*sqrt(sum(Z(:,1:s).^2,1));
   actualPercent=100*perturbNorm./exactNorm;
   assert(all(isfinite(actualPercent)) && max(abs(actualPercent-noise(p)))<1e-9,'Incorrect noise scaling.');
   NoiseAuditData(end+1,:)=[s,noise(p),r,min(actualPercent),mean(actualPercent),max(actualPercent),sqrt(mean(perturbNorm.^2))];
   R=(Q+Q')/(2*s); scale=max(norm(R,'fro'),eps);
   [w,~,flag,~,multipliers]=quadprog(2*R/scale,zeros(L,1),[],[],H,target,zeros(L,1),[],w0,opts);
   flags(idx,p,r)=flag; if flag<=0 || isempty(w), error('Inverse solver failed: m=%d, noise=%g, flag=%d',s,noise(p),flag); end
   assert(all(isfinite(w)) && norm(H*w-target,inf)<1e-6 && min(w)>-1e-7,'Infeasible weights'); weights(:,idx,p,r)=w;
   % KKT diagnostics for the scaled quadratic objective used by quadprog.
   grad=2*(R/scale)*w; eqterm=H'*multipliers.eqlin;
   stationarity=grad+eqterm-multipliers.lower;
   KKTData(end+1,:)=[s,noise(p),r,norm(stationarity,inf),norm(stationarity,inf)/max([1,norm(grad,inf),norm(eqterm,inf),norm(multipliers.lower,inf)]),norm(w.*multipliers.lower,inf),max(0,-min(multipliers.lower)),norm(H*w-target,inf),max(0,-min(w))];
   residual(idx,p,r)=sqrt(max(0,w'*R*w)); ev=eig(R/scale+H'*H); active=ev>1e-10*max(ev); nullity(idx,p,r)=sum(~active); invCond(idx,p,r)=max(ev)/min(ev(active));
   % Compare objectives in the original (unscaled) residual units.
   recoveredRMS=residual(idx,p,r); uniformRMS=sqrt(max(0,w0'*R*w0));
   ObjectiveData(end+1,:)=[s,noise(p),r,recoveredRMS,uniformRMS,100*recoveredRMS/max(uniformRMS,realmin)];
   if w'*R*w>w0'*R*w0+1e-8*scale, warning('Recovered objective exceeds feasible uniform reference.'); end
   for tt=1:2
    if tt==1, ix=1:N; else, ix=N+1:L; end
    delta=w(ix)-geoW(ix);
    GeoData(end+1,:)=[s,noise(p),r,tt,norm(delta,1)/norm(geoW(ix),1)*100,norm(delta)/norm(geoW(ix))*100,mean(abs(delta)),max(abs(delta))];
   end
   S=sparse(3*N,3*N); for j=1:N, d=dofs{j}; S(d,d)=S(d,d)+w(j)*K{j}; end
   v=kron(w(1:N),ones(3,1)); aw=zeros(N,1); aw(J)=w(N+1:end); rhs=bsxfun(@times,v,F(:,test))+bsxfun(@times,kron(aw,ones(3,1)),Tr(:,test));
   Sf=full(S(free,free)); [Y,DD]=eig((Sf+Sf')/2); dd=diag(DD); keep=dd>max(size(Sf))*eps(max(abs(dd))); forwardRank(idx,p,r)=sum(keep); minEig(idx,p,r)=min(dd);
   assert(min(dd)>=-max(size(Sf))*eps(max(abs(dd))),'Stiffness matrix has a significant negative eigenvalue.');
    assert(any(keep),'No positive stiffness eigenvalues.');
   if sum(keep)<numel(free), warning('Rank-deficient forward stiffness: m=%d, noise=%g, repeat=%d. Minimum-norm solution used.',s,noise(p),r); end
   fwdCond(idx,p,r)=max(dd)/min(dd(keep));
   pred=zeros(3*N,20); pred(free,:)=Y(:,keep)*bsxfun(@rdivide,Y(:,keep)'*rhs(free,:),dd(keep));
   forwardResidual(idx,p,r)=mean(sqrt(sum((Sf*pred(free,:)-rhs(free,:)).^2,1)));
   fwdRelResidual(idx,p,r)=100*mean(sqrt(sum((Sf*pred(free,:)-rhs(free,:)).^2,1))./max(sqrt(sum(rhs(free,:).^2,1)),realmin));
   assert(all(isfinite(pred(:))),'Nonfinite prediction.');
   err=pred-U(:,test); point=sqrt(sum(reshape(err.^2,3,N,20),1)); individual(:,idx,p,r)=reshape(mean(point,2),20,1);
   MAE(idx,p,r)=mean(point(:)); RMS(idx,p,r)=sqrt(mean(point(:).^2));
    individualRel(:,idx,p,r)=100*sqrt(sum(err.^2,1))'./sqrt(sum(U(:,test).^2,1))';
    REL(idx,p,r)=mean(individualRel(:,idx,p,r));
    BaselineData(end+1,:)=[s,noise(p),r,sum(keep),numel(free)-sum(keep),max(max(abs(pred(setdiff(1:3*N,free),:))))];
    individualRMSE(:,idx,p,r)=reshape(sqrt(mean(point.^2,2)),20,1);
   fprintf('Repeat %d | m=%d | noise=%g%% | MAE=%.4e\n',r,s,noise(p),MAE(idx,p,r));
  end
 end
end
assert(all(isfinite(weights(:))) && all(isfinite(individualRel(:))), 'Nonfinite numerical results.');
assert(isempty(intersect(train,test)) && numel(train)==max(sizes), 'Invalid training/test split.');
% Rank and energy concentration of the unnormalized training fields.
Ainfo=zeros(numel(sizes),8);
for ii=1:numel(sizes)
    mm=sizes(ii); idsTrain=train(1:mm); X=U(:,idsTrain);
    energy=sum(X.^2,1); sorted=sort(energy,'descend');
    Ainfo(ii,:)=[mm,3*nm,rank(reshape(coeff(:,:,idsTrain),3*nm,mm)),rank(X), ...
        min(sqrt(energy)),max(sqrt(energy)),sum(sorted(1:ceil(.1*mm)))/sum(energy)*100, ...
        sum(energy)^2/sum(energy.^2)];
end
TrainingInformation=array2table(Ainfo,'VariableNames',{'TrainingSize','PolynomialSpaceDimension','CoefficientRank','DisplacementRank','MinDisplacementL2','MaxDisplacementL2','Top10PercentEnergySharePercent','EnergyEffectiveSampleSize'});
writetable(TrainingInformation,fullfile(out,'training_information.csv')); disp(TrainingInformation);
% Paired predictive changes, using the same test fields and noise realization.
Achange=[];
for jj=1:numel(noise)
    nr=repeats; if noise(jj)==0, nr=1; end
    for rr0=1:nr
        e1=individualRel(:,1,jj,rr0); e2=individualRel(:,2,jj,rr0);
        d=e2-e1;
        Achange(end+1,:)=[noise(jj),rr0,mean(e1),mean(e2),mean(d),median(d),sum(d<0),sum(d>0),sum(d==0)];
    end
end
PairedPrediction=array2table(Achange,'VariableNames',{'NoisePercent','Repeat','MeanRelativeM30','MeanRelativeM50','MeanChangePercentagePoints','MedianChangePercentagePoints','ImprovedTests','WorsenedTests','UnchangedTests'});
writetable(PairedPrediction,fullfile(out,'paired_prediction.csv')); disp(PairedPrediction);
W=weights(:,:,1,1);
[mgrid,pgrid]=ndgrid(sizes,noise); avg=mean(MAE,3); sd=std(MAE,0,3); rel=mean(REL,3); rm=mean(RMS,3); rr=mean(residual,3); nr=mean(nullity,3); fr=min(forwardRank,[],3); fres=mean(forwardResidual,3);
Summary=table(mgrid(:),pgrid(:),avg(:),sd(:),rel(:),rm(:),rr(:),nr(:),fr(:),fres(:),'VariableNames',{'TrainingSize','NoisePercent','TestMAE','NoiseRepeatSD','MeanRelativeL2Percent','TestRMSE','TrainingResidualRMS','MeanNumericalNullity','MinForwardRank','ForwardResidualMean'}); 
TestCases=array2table([test(:),reshape(mean(individual(:,:,1,:),4),20,2)],'VariableNames',{'SolutionID','MAE_m30','MAE_m50'}); disp(TestCases); writetable(TestCases,fullfile(out,'noise_free_test_cases.csv'));
writetable(array2table([P,W(1:N,:),expandA(W(N+1:end,:),J,N)],'VariableNames',{'X','Y','Z','V30','V50','A30','A50'}),fullfile(out,'noise_free_weights.csv'));
% Compare recovered weights with globally uniform admissible weights.
% Average squared differences over vertices, then over noise realizations.
DV=bsxfun(@minus,weights(1:N,:,:,:),1/N);
DA=bsxfun(@minus,weights(N+1:end,:,:,:),5/nA);
MSEV=reshape(mean(DV.^2,1),2,numel(noise),repeats);
MSEA=reshape(mean(DA.^2,1),2,numel(noise),repeats);
MAPEV=reshape(100.*mean(abs(DV),1).*N,2,numel(noise),repeats);
MAPEA=reshape(100.*mean(abs(DA),1).*(nA/5),2,numel(noise),repeats);
meanRV=mean(MAPEV,3); meanRA=mean(MAPEA,3);
sdRV=std(MAPEV,0,3); sdRA=std(MAPEA,0,3);
RelativeWeightErrors=table(mgrid(:),pgrid(:),meanRV(:),meanRA(:),sdRV(:),sdRA(:), ...
 'VariableNames',{'TrainingSize','NoisePercent','DomainMeanRelativePercent','BoundaryMeanRelativePercent','DomainRelativeSD','BoundaryRelativeSD'});
disp(RelativeWeightErrors); writetable(RelativeWeightErrors,fullfile(out,'uniform_weight_mean_relative.csv'));
% Independent realization diagnostics for Figure 4 (no duplicated zero noise).
Arel=[];
for jj=1:numel(noise)
    nr0=repeats; if noise(jj)==0, nr0=1; end
    for ii=1:numel(sizes)
        for rr0=1:nr0
            for tt=1:2
                if tt==1, ix=1:N; expected=MAPEV(ii,jj,rr0);
                else, ix=N+1:L; expected=MAPEA(ii,jj,rr0); end
                d=100*abs(weights(ix,ii,jj,rr0)-w0(ix))./w0(ix);
                assert(abs(mean(d)-expected)<1e-9*max(1,expected),'Relative metric mismatch.');
                Arel(end+1,:)=[sizes(ii),noise(jj),rr0,tt,mean(d),median(d),std(d,1),max(d),sqrt(mean(d.^2)),100*mean(d>100)];
            end
        end
    end
end
RelativeByRepeat=array2table(Arel,'VariableNames',{'TrainingSize','NoisePercent','Repeat','WeightType','MeanRelativePercent','MedianRelativePercent','SpatialSDPercent','MaxRelativePercent','RMSRelativePercent','VerticesAbove100Percent'});
relativeLabels={'DomainVolume';'NeumannArea'};
RelativeByRepeat.WeightType=relativeLabels(RelativeByRepeat.WeightType);
assert(height(RelativeByRepeat)==28 && height(RelativeWeightErrors)==6,'Incorrect relative table dimensions.');
writetable(RelativeByRepeat,fullfile(out,'uniform_weight_relative_by_repeat.csv'));
% Paired differences in Figure 4 metrics: negative means closer to uniform.
Arel=[];
for jj=1:numel(noise)
    nr0=repeats; if noise(jj)==0, nr0=1; end
    for rr0=1:nr0
        Arel(end+1,:)=[noise(jj),rr0,MAPEV(1,jj,rr0),MAPEV(2,jj,rr0),MAPEV(2,jj,rr0)-MAPEV(1,jj,rr0),MAPEA(1,jj,rr0),MAPEA(2,jj,rr0),MAPEA(2,jj,rr0)-MAPEA(1,jj,rr0)];
    end
end
RelativePaired=array2table(Arel,'VariableNames',{'NoisePercent','Repeat','DomainM30Percent','DomainM50Percent','DomainChangePP','BoundaryM30Percent','BoundaryM50Percent','BoundaryChangePP'});
assert(height(RelativePaired)==7,'Incorrect paired row count.');
writetable(RelativePaired,fullfile(out,'uniform_weight_relative_paired.csv'));
disp(RelativeByRepeat); disp(RelativePaired);

meanV=mean(MSEV,3); meanA=mean(MSEA,3);
sdV=std(MSEV,0,3); sdA=std(MSEA,0,3);
WeightErrors=table(mgrid(:),pgrid(:),meanV(:),meanA(:),sdV(:),sdA(:), ...
 'VariableNames',{'TrainingSize','NoisePercent','VolumeMSE','BoundaryMSE','VolumeMSE_SD','BoundaryMSE_SD'});
disp(WeightErrors); writetable(WeightErrors,fullfile(out,'uniform_weight_mse.csv'));
UniformWeights=table(P(:,1),P(:,2),P(:,3),ones(N,1)/N,expandA(5*ones(nA,1)/nA,J,N),'VariableNames',{'X','Y','Z','UniformV','UniformA'});
writetable(UniformWeights,fullfile(out,'uniform_weights.csv'));
% Spatial statistics for each reconstruction, then average over repeats.
VolumeStatisticsByRepeat=weight_statistics(weights(1:N,:,:,:),sizes,noise,repeats,1/N);
AreaStatisticsByRepeat=weight_statistics(weights(N+1:end,:,:,:),sizes,noise,repeats,5/nA);
VolumeStatistics=summarize_weight_statistics(VolumeStatisticsByRepeat,sizes,noise);
AreaStatistics=summarize_weight_statistics(AreaStatisticsByRepeat,sizes,noise);
disp(VolumeStatistics); disp(AreaStatistics);
writetable(VolumeStatistics,fullfile(out,'volume_weight_statistics.csv'));
writetable(AreaStatistics,fullfile(out,'area_weight_statistics.csv'));
writetable(VolumeStatisticsByRepeat,fullfile(out,'volume_weight_statistics_by_repeat.csv'));
writetable(AreaStatisticsByRepeat,fullfile(out,'area_weight_statistics_by_repeat.csv'));
Summary.Properties.VariableNames{strcmp(Summary.Properties.VariableNames,'NoiseRepeatSD')}='TestMAE_SD';
Summary.MeanRelativeL2_SD=reshape(std(REL,0,3),[],1);
Summary.TestRMSE_SD=reshape(std(RMS,0,3),[],1);
Summary=Summary(:,{'TrainingSize','NoisePercent','TestMAE','TestMAE_SD','MeanRelativeL2Percent','MeanRelativeL2_SD','TestRMSE','TestRMSE_SD','TrainingResidualRMS','MeanNumericalNullity','MinForwardRank','ForwardResidualMean'});
disp(Summary); writetable(Summary,fullfile(out,'summary.csv'));
% Per-test metrics for every configuration and realization.
[si,mi,pi,ri]=ndgrid(1:numel(test),1:numel(sizes),1:numel(noise),1:repeats);
TestAll=table(reshape(test(si(:)),[],1),reshape(sizes(mi(:)),[],1), ...
 reshape(noise(pi(:)),[],1),ri(:),individual(:),individualRMSE(:),individualRel(:), ...
 'VariableNames',{'SolutionID','TrainingSize','NoisePercent','Repeat','MAE','RMSE','RelativeL2Percent'});
TestAll=TestAll(TestAll.NoisePercent~=0 | TestAll.Repeat==1,:);
writetable(TestAll,fullfile(out,'all_test_cases.csv'));
TestCasesRelative=array2table([test(:),reshape(individualRel(:,:,1,1),20,2)], ...
 'VariableNames',{'SolutionID','REL_m30','REL_m50'});
writetable(TestCasesRelative,fullfile(out,'noise_free_test_cases_relative.csv'));
% Population variance across the two selected m values, within each repeat.
% Average these variances over repeats; do not mix noise and m variation.
VarByRepeat=reshape(var(weights,1,2),L,numel(noise),repeats);
VarM=mean(VarByRepeat,3);
VarRelative=bsxfun(@rdivide,VarM,w0.^2); % dimensionless, not percent
[vi,ni]=ndgrid(1:L,1:numel(noise)); ids=[(1:N)';J(:)]; kind=[repmat({'Volume'},N,1);repmat({'Area'},nA,1)];
vertex=ids(vi(:)); xyz=P(vertex,:);
VarianceTable=table(vertex,kind(vi(:)),xyz(:,1),xyz(:,2),xyz(:,3),reshape(noise(ni(:)),[],1),VarM(:),VarRelative(:), ...
 'VariableNames',{'VertexID','WeightType','X','Y','Z','NoisePercent','VarianceAcrossM','NormalizedVarianceAcrossM'});
writetable(VarianceTable,fullfile(out,'vertex_variance_across_m.csv'));
% All recovered weights and their absolute/relative deviations at each vertex.
[wi,mi,pi,ri]=ndgrid(1:L,1:numel(sizes),1:numel(noise),1:repeats);
ref=w0(wi(:)); vertex=ids(wi(:));
AllWeights=table(vertex,kind(wi(:)),reshape(sizes(mi(:)),[],1),reshape(noise(pi(:)),[],1),ri(:),weights(:),ref,abs(weights(:)-ref),100*abs(weights(:)-ref)./ref, ...
 'VariableNames',{'VertexID','WeightType','TrainingSize','NoisePercent','Repeat','RecoveredWeight','UniformReference','AbsoluteDeviation','RelativeDeviationPercent'});
AllWeights=AllWeights(AllWeights.NoisePercent~=0 | AllWeights.Repeat==1,:);
writetable(AllWeights,fullfile(out,'all_recovered_weights.csv'));
% Cumulative vertexwise statistics for noise-free reconstructions.
% Each column of W is one inverse solution, not an individual training field.
W=weights(:,:,1,1); ends=2:numel(sizes); ng=numel(ends);
CumMean=zeros(L,ng); CumVar=CumMean;
for g=1:ng
    CumMean(:,g)=mean(W(:,1:ends(g)),2);
    CumVar(:,g)=var(W(:,1:ends(g)),1,2); % population variance
end
CumSD=sqrt(CumVar);
CumNormalizedVar=bsxfun(@rdivide,CumVar,w0.^2);
[wi,gi]=ndgrid(1:L,1:ng); vertex=ids(wi(:)); xyz=P(vertex,:);
GroupLabels=arrayfun(@(k) sprintf('%d ',sizes(1:k)),ends,'UniformOutput',false);
GroupLabels=cellfun(@strtrim,GroupLabels,'UniformOutput',false);
CumulativeStats=table(vertex,kind(wi(:)),xyz(:,1),xyz(:,2),xyz(:,3), ...
    reshape(GroupLabels(gi(:)),[],1),reshape(ends(gi(:)),[],1), ...
    reshape(sizes(ends(gi(:))),[],1),CumMean(:),CumVar(:),CumSD(:),CumNormalizedVar(:), ...
    'VariableNames',{'VertexID','WeightType','X','Y','Z','TrainingSizes','NumReconstructions','MaxTrainingSize','MeanWeight','PopulationVariance','StandardDeviation','NormalizedVariance'});
writetable(CumulativeStats,fullfile(out,'noise_free_cumulative_vertex_statistics.csv'));
% Spatial summaries of the vertexwise statistics, separately by weight type.
cs=zeros(2*ng,8); types=cell(2*ng,1); groups=types;
for g=1:ng
    for t=1:2
        if t==1, ix=1:N; types{2*g-2+t}='Volume'; else, ix=N+1:L; types{2*g-2+t}='Area'; end
        k=2*g-2+t; groups{k}=GroupLabels{g}; v=CumVar(ix,g); a=CumMean(ix,g);
        cs(k,:)=[ends(g),sizes(ends(g)),sum(a),mean(a),mean(v),max(v),sqrt(mean(v)),mean(CumNormalizedVar(ix,g))];
    end
end
CumulativeSummary=[table(groups,types,'VariableNames',{'TrainingSizes','WeightType'}), ...
    array2table(cs,'VariableNames',{'NumReconstructions','MaxTrainingSize','SumMeanWeights','SpatialMeanWeight','SpatialMeanVariance','MaxVertexVariance','RMSVertexSD','SpatialMeanNormalizedVariance'})];
disp(CumulativeSummary);
writetable(CumulativeSummary,fullfile(out,'noise_free_cumulative_summary.csv'));
% Additional diagnostics: consecutive reconstruction changes, noise-free.
ChangeData=zeros(2*ng,9); ChangeType=cell(2*ng,1);
for g=1:ng
    for t=1:2
        if t==1, ix=1:N; ChangeType{2*g-2+t}='Volume'; else, ix=N+1:L; ChangeType{2*g-2+t}='Area'; end
        k=2*g-2+t; prev=W(ix,g); next=W(ix,g+1); delta=next-prev;
        ChangeData(k,:)=[sizes(g),sizes(g+1),norm(delta),100*norm(delta)/norm(prev),mean(abs(delta)),max(abs(delta)),norm(next-W(ix,end)),100*norm(next-W(ix,end))/norm(W(ix,end)),100*norm(CumMean(ix,g)-w0(ix))/norm(w0(ix))];
    end
end
ConsecutiveChanges=[table(ChangeType,'VariableNames',{'WeightType'}),array2table(ChangeData,'VariableNames',{'PreviousM','CurrentM','AbsoluteL2Change','RelativeL2ChangePercent','MeanAbsoluteChange','MaxAbsoluteChange','L2DistanceToM50','RelativeDistanceToM50Percent','CumulativeMeanDeviationFromUniformPercent'})];
writetable(ConsecutiveChanges,fullfile(out,'noise_free_consecutive_changes.csv')); disp(ConsecutiveChanges);
% Separate vertex tables and identify the most variable vertex per group.
writetable(CumulativeStats(strcmp(CumulativeStats.WeightType,'Volume'),:),fullfile(out,'noise_free_volume_statistics.csv'));
writetable(CumulativeStats(strcmp(CumulativeStats.WeightType,'Area'),:),fullfile(out,'noise_free_area_statistics.csv'));
PeakVertex=zeros(2*ng,1); PeakVariance=PeakVertex;
for g=1:ng
    for t=1:2
        if t==1, ix=1:N; else, ix=N+1:L; end
        k=2*g-2+t; [PeakVariance(k),j]=max(CumVar(ix,g)); PeakVertex(k)=ids(ix(j));
    end
end
PeakStatistics=[CumulativeSummary(:,{'TrainingSizes','WeightType'}),table(PeakVertex,PeakVariance)];
writetable(PeakStatistics,fullfile(out,'noise_free_peak_variance.csv'));
% Independent-realization diagnostics (zero noise is counted only once).
[SolverDiagnostics,PredictionDistribution,NoiseSensitivity,TrainingSizeSensitivity,DiagnosticSummary]=extra_diagnostics(weights,sizes,noise,individual,individualRel,individualRMSE,flags,residual,nullity,forwardRank,invCond,fwdCond,fwdRelResidual,minEig,N);
writetable(SolverDiagnostics,fullfile(out,'solver_diagnostics.csv'));
writetable(PredictionDistribution,fullfile(out,'prediction_distribution.csv'));
writetable(NoiseSensitivity,fullfile(out,'noise_sensitivity.csv'));
writetable(TrainingSizeSensitivity,fullfile(out,'training_size_sensitivity.csv'));
writetable(DiagnosticSummary,fullfile(out,'diagnostic_summary.csv')); disp(DiagnosticSummary);
% Additional audit tables: actual noise, objective and relative weight deviations.
NoiseAudit=array2table(NoiseAuditData,'VariableNames',{'TrainingSize','NoisePercent','Repeat','MinActualPercent','MeanActualPercent','MaxActualPercent','AbsolutePerturbationRMS'});
ObjectiveComparison=array2table(ObjectiveData,'VariableNames',{'TrainingSize','NoisePercent','Repeat','RecoveredResidualRMS','UniformResidualRMS','RecoveredToUniformPercent'});
A=[];
for j=1:numel(noise)
    nr=repeats; if noise(j)==0, nr=1; end
    for i=1:numel(sizes)
        for r=1:nr
            for t=1:2
                if t==1, ix=1:N; else, ix=N+1:L; end
                w=weights(ix,i,j,r); ref=w0(ix); d=w-ref;
                A(end+1,:)=[sizes(i),noise(j),r,t,norm(d,1)/norm(ref,1)*100,norm(d)/norm(ref)*100,mean(abs(d)),sum(w<=1e-8*max(ref))];
            end
        end
    end
end
UniformDeviation=array2table(A,'VariableNames',{'TrainingSize','NoisePercent','Repeat','WeightType','RelativeL1Percent','RelativeL2Percent','MeanAbsoluteDeviation','NearZeroWeights'});
labels={'DomainVolume';'NeumannArea'}; UniformDeviation.WeightType=labels(UniformDeviation.WeightType);
writetable(NoiseAudit,fullfile(out,'noise_audit.csv'));
writetable(ObjectiveComparison,fullfile(out,'objective_comparison.csv'));
writetable(UniformDeviation,fullfile(out,'uniform_relative_deviation.csv'));
assert(height(NoiseAudit)==14 && height(ObjectiveComparison)==14 && height(UniformDeviation)==28,'Unexpected audit row count.');
disp(NoiseAudit); disp(ObjectiveComparison); disp(UniformDeviation);
GeometricDeviation=array2table(GeoData,'VariableNames',{'TrainingSize','NoisePercent','Repeat','WeightType','RelativeL1Percent','RelativeL2Percent','MeanAbsoluteDeviation','MaxAbsoluteDeviation'});
GeometricDeviation.WeightType=labels(GeometricDeviation.WeightType);
ForwardAudit=array2table(BaselineData,'VariableNames',{'TrainingSize','NoisePercent','Repeat','ForwardRank','ForwardNullity','MaxDirichletViolation'});
assert(height(GeometricDeviation)==28 && height(ForwardAudit)==14,'Unexpected new audit row count.');
assert(all(ForwardAudit.MaxDirichletViolation==0),'Dirichlet violation.');
writetable(GeometricDeviation,fullfile(out,'geometric_weight_deviation.csv'));
writetable(ForwardAudit,fullfile(out,'forward_constraint_audit.csv'));
disp(GeometricDeviation); disp(ForwardAudit);
% Compare predictions with fixed reference models, using paired test fields.
KKTDiagnostics=array2table(KKTData,'VariableNames',{'TrainingSize','NoisePercent','Repeat','StationarityInf','ScaledStationarityInf','ComplementarityInf','DualViolation','EqualityViolation','LowerBoundViolation'});
assert(height(KKTDiagnostics)==14,'Incorrect KKT row count.');
writetable(KKTDiagnostics,fullfile(out,'inverse_kkt_diagnostics.csv'));
A=[];
for j=1:numel(noise)
    nr0=repeats; if noise(j)==0, nr0=1; end
    for i=1:numel(sizes)
        for r=1:nr0
            e=individualRel(:,i,j,r);
            for b=1:2
                ref=ReferenceTestCases.RelativeL2Percent(ReferenceTestCases.ReferenceID==b);
                delta=e-ref;
                A(end+1,:)=[sizes(i),noise(j),r,b,mean(e),mean(ref),mean(delta),median(delta),sum(delta<0),sum(delta>0),sum(delta==0)];
            end
        end
    end
end
ReferenceComparison=array2table(A,'VariableNames',{'TrainingSize','NoisePercent','Repeat','ReferenceID','RecoveredMeanRelativePercent','ReferenceMeanRelativePercent','MeanChangePP','MedianChangePP','ImprovedTests','WorsenedTests','UnchangedTests'});
assert(height(ReferenceComparison)==28 && height(ReferenceTestCases)==40,'Incorrect reference comparison size.');
writetable(ReferenceComparison,fullfile(out,'reference_prediction_comparison.csv'));
disp(KKTDiagnostics); disp(ReferenceComparison);
% Compact publication-oriented summary, one row per configuration.
ScientificSummary=Summary(:,{'TrainingSize','NoisePercent','TestMAE','TestMAE_SD','MeanRelativeL2Percent','MeanRelativeL2_SD','TestRMSE','TrainingResidualRMS'});
ScientificSummary.DomainVolumeMSE=meanV(:);
ScientificSummary.NeumannAreaMSE=meanA(:);
ScientificSummary.DomainVolumeMeanRelativePercent=meanRV(:);
ScientificSummary.NeumannAreaMeanRelativePercent=meanRA(:);
ScientificSummary.ForwardMeanRelativeResidualPercent=reshape(mean(fwdRelResidual,3),[],1);
ScientificSummary.MinForwardRank=fr(:);
ScientificSummary.MaxForwardNullity=numel(free)-fr(:);
ScientificSummary.UniformTestRelativePercent=repmat(ReferencePrediction.MeanRelativeL2Percent(1),height(ScientificSummary),1);
ScientificSummary.GeometricTestRelativePercent=repmat(ReferencePrediction.MeanRelativeL2Percent(2),height(ScientificSummary),1);
ScientificSummary.ChangeVsUniformPP=ScientificSummary.MeanRelativeL2Percent-ScientificSummary.UniformTestRelativePercent;
ScientificSummary.ChangeVsGeometricPP=ScientificSummary.MeanRelativeL2Percent-ScientificSummary.GeometricTestRelativePercent;
assert(height(ScientificSummary)==6,'Incorrect scientific summary size.');
writetable(ScientificSummary,fullfile(out,'scientific_summary.csv')); disp(ScientificSummary);
% Dimensionless distribution distances to uniform and geometric references.
A=[];
for jj=1:numel(noise)
 nr0=repeats; if noise(jj)==0, nr0=1; end
 for ii=1:numel(sizes)
  for rr0=1:nr0
   for tt=1:2
    if tt==1, ix=1:N; else, ix=N+1:L; end
    v=max(weights(ix,ii,jj,rr0),0); v=v/sum(v);
    for bb=1:2
     if bb==1, ref=w0(ix); else, ref=geoW(ix); end
     ref=ref/sum(ref);
     A(end+1,:)=[sizes(ii),noise(jj),rr0,tt,bb,.5*sum(abs(v-ref)),sqrt(sum((sqrt(v)-sqrt(ref)).^2)/2),1/sum(v.^2)];
    end
   end
  end
 end
end
DistributionDistances=array2table(A,'VariableNames',{'TrainingSize','NoisePercent','Repeat','WeightType','ReferenceID','TotalVariation','Hellinger','EffectiveVertexCount'});
weightLabels={'DomainVolume';'NeumannArea'};
DistributionDistances.WeightType=weightLabels(DistributionDistances.WeightType);
assert(height(DistributionDistances)==56 && all(DistributionDistances.TotalVariation<=1+1e-12),'Invalid distribution distances.');
writetable(DistributionDistances,fullfile(out,'weight_distribution_distances.csv'));
save(fullfile(out,'results.mat'),'ScientificSummary','DistributionDistances','ReferencePrediction','ReferenceTestCases','ReferenceComparison','KKTDiagnostics','GridReference','GeometricDeviation','ForwardAudit','geoW','Nrequested','NoiseAudit','ObjectiveComparison','UniformDeviation','TrainingInformation','PairedPrediction','SolverDiagnostics','PredictionDistribution','NoiseSensitivity','TrainingSizeSensitivity','DiagnosticSummary','invCond','fwdCond','fwdRelResidual','minEig','n','h','N','P','T','E','B','D','J','CellComplexInfo','U','F','Tr','coeff','amplitude','logAmplitudeRange','PolynomialMagnitudes','ex','train','test','sizes','noise','repeats','weights','MAE','REL','RMS','residual','nullity','flags','forwardRank','forwardResidual','individual','Summary','TestCases','WeightErrors','UniformWeights','MSEV','MSEA','MAPEV','MAPEA','RelativeWeightErrors','RelativeByRepeat','RelativePaired','VolumeStatistics','AreaStatistics','VolumeStatisticsByRepeat','AreaStatisticsByRepeat','individualRel','individualRMSE','TestAll','TestCasesRelative','VarByRepeat','VarM','VarRelative','VarianceTable','AllWeights','w0','CumMean','CumVar','CumSD','CumNormalizedVar','CumulativeStats','CumulativeSummary','GroupLabels','ends','ConsecutiveChanges','PeakStatistics'); fprintf('Results saved in %s\n',out);
plot_results(P,T,D,J,W,sizes,noise,mean(MAE,3),mean(REL,3),meanV,meanA,meanRV,meanRA,CumMean,CumVar,GroupLabels,out);
end
function A=expandA(w,J,N)
A=zeros(N,size(w,2)); A(J,:)=w;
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
N=size(P,1); BV=unique(B(:)); isD=all(ismember(B,D),2);
v=P(T(:,2),:)-P(T(:,1),:); w=P(T(:,3),:)-P(T(:,1),:); z=P(T(:,4),:)-P(T(:,1),:);
vol=abs(sum(cross(v,w,2).*z,2))/6;
ar=sqrt(sum(cross(P(B(:,2),:)-P(B(:,1),:),P(B(:,3),:)-P(B(:,1),:),2).^2,2))/2;
faces=unique(sort([T(:,[1 2 3]);T(:,[1 2 4]);T(:,[1 3 4]);T(:,[2 3 4])],2),'rows');
be=unique(sort([B(:,[1 2]);B(:,[1 3]);B(:,[2 3])],2),'rows');
chi=N-size(E,1)+size(faces,1)-size(T,1); chib=numel(BV)-size(be,1)+size(B,1);
assert(chi==1 && chib==2 && abs(sum(ar)-6)<1e-10 && abs(sum(ar(isD))-1)<1e-10,'Invalid cube topology or boundary area.');
Quantity={'Total vertices';'Total edges';'Total triangular faces';'Total tetrahedra';'Interior vertices';'Boundary vertices';'Boundary faces';'Boundary vertices (%)';'Dirichlet vertices';'Neumann vertices';'Dirichlet faces';'Neumann faces';'Euler characteristic (complex)';'Euler characteristic (boundary)';'Domain volume';'Total boundary area';'Dirichlet boundary area';'Neumann boundary area';'Total displacement DOFs';'Free displacement DOFs';'Constrained displacement DOFs';'Unknown domain weights';'Unknown boundary weights';'Total unknown weights'};
Value=[N;size(E,1);size(faces,1);size(T,1);N-numel(BV);numel(BV);size(B,1);100*numel(BV)/N;numel(D);numel(J);sum(isD);sum(~isD);chi;chib;sum(vol);sum(ar);sum(ar(isD));sum(ar(~isD));3*N;numel(free);3*N-numel(free);N;numel(J);N+numel(J)];
Info=table(Quantity,Value);
end

function plot_results(P,T,D,J,W,sizes,noise,mae,rel,mv,ma,rv,ra,cm,cv,labels,out)
N=size(P,1);
for k=1:5
 try
  fig=figure(k); clf(fig); set(fig,'Visible','on','Color','w','Units','pixels','Position',[80 80 1000 680],'PaperPositionMode','auto');
  colormap(fig,parula(256));
  switch k
   case 1
    ax=axes('Parent',fig,'Position',[.055 .35 .22 .30]); mesh_panel(ax,P,T,D);
    for i=1:2
     ax=axes('Parent',fig,'Position',[.34+.32*(i-1) .57 .23 .32]); weight_panel(ax,P,1:N,W(1:N,i),max(max(W(1:N,:))),sprintf('Domain volume: m = %d',sizes(i)));
     ax=axes('Parent',fig,'Position',[.34+.32*(i-1) .10 .23 .32]); weight_panel(ax,P,J,W(N+1:end,i),max(max(W(N+1:end,:))),sprintf('Boundary area: m = %d',sizes(i)));
    end
    name='figure1_weights';
   case 2
    subplot(2,1,1); heatmap_values(noise,sizes,mae,'Mean absolute displacement error (MAE)',false);
    subplot(2,1,2); heatmap_values(noise,sizes,rel,'Mean relative displacement error (20 tests)',true);
    name='figure2_test_error';
   case 3
    subplot(2,1,1); heatmap_values(noise,sizes,mv,'Domain volume: MSE against uniform weights',false);
    subplot(2,1,2); heatmap_values(noise,sizes,ma,'Boundary area: MSE against uniform weights',false);
    name='figure3_uniform_weight_mse';
   case 4
    subplot(2,1,1); heatmap_values(noise,sizes,rv,'Domain volume: mean relative error (%) against uniform weights',true);
    subplot(2,1,2); heatmap_values(noise,sizes,ra,'Boundary area: mean relative error (%) against uniform weights',true);
    name='figure4_uniform_weight_mean_relative';
   case 5
    name='figure5_combined_statistics';
    ax=axes('Parent',fig,'Position',[.055 .335 .22 .30]); mesh_panel(ax,P,T,D);
    for row=1:2
     if row==1
      ix=1:N; nodes=1:N; kind='Domain volume'; y=.57;
     else
      ix=N+1:size(W,1); nodes=J; kind='Neumann area'; y=.10;
     end
     ax=axes('Parent',fig,'Position',[.36 y .23 .30]); weight_panel(ax,P,nodes,cm(ix,1),max(cm(ix,1)),{kind,'Mean (m = 30, 50)'});
     ax=axes('Parent',fig,'Position',[.68 y .23 .30]); weight_panel(ax,P,nodes,cv(ix,1),max(cv(ix,1)),{kind,'Variance (m = 30, 50)'});
    end
  end
  drawnow;
  savefig(fig,fullfile(out,[name '.fig']));
  print(fig,fullfile(out,[name '.png']),'-dpng','-r300');
 catch ME
  warning('Figure %d failed: %s',k,ME.message);
  fid=fopen(fullfile(out,'graphics_errors.txt'),'a');
  if fid>=0, fprintf(fid,'Figure %d: %s\n',k,getReport(ME,'extended','hyperlinks','off')); fclose(fid); end
 end
end
end

function heatmap_values(noise,sizes,data,ttl,ispercent)
imagesc(data); axis xy; colorbar;
set(gca,'XTick',1:numel(noise),'XTickLabel',arrayfun(@(x) sprintf('%g%%',x),noise,'UniformOutput',false),'YTick',1:numel(sizes),'YTickLabel',arrayfun(@num2str,sizes,'UniformOutput',false),'FontSize',11,'LineWidth',1);
xlabel('Training displacement noise (%)','FontSize',12); ylabel('Training solutions (m)','FontSize',12); title(ttl,'FontSize',13);
lo=min(data(:)); hi=max(data(:));
for i=1:numel(sizes)
 for j=1:numel(noise)
  if ispercent, fmt='%.3g%%'; else, fmt='%.2e'; end
  if data(i,j)>lo+.55*(hi-lo), tc='k'; else, tc='w'; end
  text(j,i,sprintf(fmt,data(i,j)),'HorizontalAlignment','center','FontSize',14,'FontWeight','bold','Color',tc);
 end
end
end

function mesh_panel(ax,P,T,D)
E=edges(triangulation(T,P)); X=[P(E(:,1),1),P(E(:,2),1),nan(size(E,1),1)]'; Y=[P(E(:,1),2),P(E(:,2),2),nan(size(E,1),1)]'; Z=[P(E(:,1),3),P(E(:,2),3),nan(size(E,1),1)]';
line('Parent',ax,'XData',X(:),'YData',Y(:),'ZData',Z(:),'Color',[.65 .69 .73],'LineWidth',.4);
hold(ax,'on'); scatter3(ax,P(D,1),P(D,2),P(D,3),12,'r','filled'); hold(ax,'off');
format_cube(ax); title(ax,{'Regular tetrahedral grid','Red: Dirichlet (y = 0)'},'FontSize',12);
end
function weight_panel(ax,P,ids,vals,mx,ttl)
ids=ids(:); vals=vals(:); assert(numel(ids)==numel(vals) && all(isfinite(vals)),'Invalid weights.');
scatter3(ax,P(ids,1),P(ids,2),P(ids,3),18,vals,'filled');
format_cube(ax); colormap(ax,parula(256)); set(ax,'CLim',[0 max(mx,eps)]);
pos=get(ax,'Position'); cb=colorbar(ax); set(ax,'Position',pos); set(cb,'Position',[pos(1)+pos(3)+.012 pos(2) .012 pos(4)],'FontSize',10);
title(ax,ttl,'FontSize',12,'FontWeight','bold');
end
function format_cube(ax)
set(ax,'XLim',[-.04 1.04],'YLim',[-.04 1.04],'ZLim',[-.04 1.04],'DataAspectRatio',[1 1 1],'XTick',[0 1],'YTick',[0 1],'ZTick',[0 1],'FontSize',10,'Box','on');
view(ax,[-35 25]); xlabel(ax,'x'); ylabel(ax,'y'); zlabel(ax,'z'); grid(ax,'on');
end

function T=weight_statistics(W,sizes,noise,repeats,u)
% Each row describes one spatial distribution, not pooled realizations.
n=size(W,1); rows=numel(sizes)*(1+(numel(noise)-1)*repeats);
A=zeros(rows,15); k=0;
for j=1:numel(noise)
    nr=repeats; if noise(j)==0, nr=1; end
    for i=1:numel(sizes)
        for r=1:nr
            w=W(:,i,j,r); k=k+1;
            A(k,:)=[sizes(i),noise(j),r,mean(w),var(w,1),std(w,1),min(w),max(w),sum(w),u,0,0,u,u,n*u];
        end
    end
end
T=array2table(A,'VariableNames',{'TrainingSize','NoisePercent','Repeat','RecoveredMean','RecoveredVariance','RecoveredSD','RecoveredMin','RecoveredMax','RecoveredSum','UniformMean','UniformVariance','UniformSD','UniformMin','UniformMax','UniformSum'});
end

function T=summarize_weight_statistics(B,sizes,noise)
% Mean of spatial statistics across independent noise realizations.
[m,p]=ndgrid(sizes,noise); A=zeros(numel(m),13);
for k=1:numel(m)
    ix=B.TrainingSize==m(k) & B.NoisePercent==p(k);
    A(k,:)=[sum(ix),mean(B{ix,4:end},1)];
end
T=[table(m(:),p(:),'VariableNames',{'TrainingSize','NoisePercent'}), ...
    array2table(A,'VariableNames',[{'NumRealizations'},B.Properties.VariableNames(4:end)])];
end

function [S,P,B,C,D]=extra_diagnostics(W,m,p,ae,re,rm,flags,res,nul,rankF,ic,fc,fr,me,N)
A=[]; Q=[]; X=[]; Y=[]; G=[];
for j=1:numel(p)
    nr=size(W,4); if p(j)==0, nr=1; end
    for i=1:numel(m)
        for r=1:nr
            w=W(:,i,j,r); v=w(1:N); a=w(N+1:end);
            A(end+1,:)=[m(i),p(j),r,flags(i,j,r),res(i,j,r),nul(i,j,r),rankF(i,j,r),ic(i,j,r),fc(i,j,r),fr(i,j,r),me(i,j,r),abs(sum(v)-1),abs(sum(a)-5),min(w)];
            e=ae(:,i,j,r); f=re(:,i,j,r); g=rm(:,i,j,r);
            Q(end+1,:)=[m(i),p(j),r,mean(e),median(e),std(e),max(e),mean(f),median(f),std(f),max(f),mean(g)];
            for t=1:2
                if t==1, ix=1:N; else, ix=N+1:size(W,1); end
                ref=W(ix,i,1,1); delta=w(ix)-ref;
                X(end+1,:)=[m(i),p(j),r,t,norm(delta),100*norm(delta)/norm(ref),mean(abs(delta)),max(abs(delta))];
                if i==numel(m)
                    ref=W(ix,1,j,r); delta=w(ix)-ref;
                    Y(end+1,:)=[m(1),m(end),p(j),r,t,norm(delta),100*norm(delta)/norm(ref),mean(abs(delta)),max(abs(delta))];
                end
            end
        end
        k=A(:,1)==m(i)&A(:,2)==p(j); b=X(:,1)==m(i)&X(:,2)==p(j);
        G(end+1,:)=[m(i),p(j),nr,mean(Q(k,4)),mean(Q(k,8)),max(Q(k,11)),std(Q(k,8)),mean(X(b&X(:,4)==1,6)),mean(X(b&X(:,4)==2,6)),max(A(k,12)),max(A(k,13)),min(A(k,14)),max(A(k,10))];
    end
end
S=array2table(A,'VariableNames',{'TrainingSize','NoisePercent','Repeat','ExitFlag','TrainingResidualRMS','AugmentedNullity','ForwardRank','AugmentedEffectiveCondition','ForwardEffectiveCondition','ForwardMeanRelativeResidualPercent','MinStiffnessEigenvalue','DomainSumError','BoundarySumError','MinWeight'});
P=array2table(Q,'VariableNames',{'TrainingSize','NoisePercent','Repeat','MeanMAE','MedianMAE','SDMAE','MaxMAE','MeanRelativePercent','MedianRelativePercent','SDRelativePercent','MaxRelativePercent','MeanTestRMSE'});
B=array2table(X,'VariableNames',{'TrainingSize','NoisePercent','Repeat','WeightType','AbsoluteL2Change','RelativeL2ChangePercent','MeanAbsoluteChange','MaxAbsoluteChange'});
C=array2table(Y,'VariableNames',{'PreviousM','CurrentM','NoisePercent','Repeat','WeightType','AbsoluteL2Change','RelativeL2ChangePercent','MeanAbsoluteChange','MaxAbsoluteChange'});
D=array2table(G,'VariableNames',{'TrainingSize','NoisePercent','NumRealizations','MeanMAE','MeanRelativePercent','MaxRelativePercent','BetweenRepeatRelativeSD','DomainNoiseChangePercent','BoundaryNoiseChangePercent','MaxDomainSumError','MaxBoundarySumError','MinWeight','MaxForwardMeanRelativeResidualPercent'});
labels={'DomainVolume';'NeumannArea'}; B.WeightType=labels(B.WeightType); C.WeightType=labels(C.WeightType);
end

function [Summary,Tests]=reference_predictions(w0,geoW,K,dofs,J,free,N,F,Tr,U,test)
% ReferenceID 1: uniform weights; 2: geometric quadrature weights.
A=zeros(2,8); B=zeros(2*numel(test),5);
for b=1:2
    if b==1, w=w0; else, w=geoW; end
    S=sparse(3*N,3*N);
    for j=1:N, d=dofs{j}; S(d,d)=S(d,d)+w(j)*K{j}; end
    aw=zeros(N,1); aw(J)=w(N+1:end);
    rhs=bsxfun(@times,kron(w(1:N),ones(3,1)),F(:,test))+bsxfun(@times,kron(aw,ones(3,1)),Tr(:,test));
    Sf=full(S(free,free)); [Y,D]=eig((Sf+Sf')/2); dd=diag(D);
    tol=max(size(Sf))*eps(max(abs(dd))); keep=dd>tol;
    assert(any(keep) && min(dd)>=-tol,'Invalid reference stiffness spectrum.');
    pred=zeros(3*N,numel(test)); pred(free,:)=Y(:,keep)*bsxfun(@rdivide,Y(:,keep)'*rhs(free,:),dd(keep));
    err=pred-U(:,test); point=reshape(sqrt(sum(reshape(err.^2,3,N,numel(test)),1)),N,[]);
    mae=mean(point,1); rmse=sqrt(mean(point.^2,1)); rel=100*sqrt(sum(err.^2,1))./sqrt(sum(U(:,test).^2,1));
    res=100*sqrt(sum((Sf*pred(free,:)-rhs(free,:)).^2,1))./max(sqrt(sum(rhs(free,:).^2,1)),realmin);
    assert(all(isfinite(pred(:))) && all(isfinite(rel)),'Invalid reference prediction.');
    A(b,:)=[b,mean(mae),sqrt(mean(point(:).^2)),mean(rel),sum(keep),numel(free)-sum(keep),max(dd)/min(dd(keep)),mean(res)];
    ix=(b-1)*numel(test)+(1:numel(test)); B(ix,:)=[b*ones(numel(test),1),test(:),mae(:),rmse(:),rel(:)];
end
Summary=array2table(A,'VariableNames',{'ReferenceID','TestMAE','TestRMSE','MeanRelativeL2Percent','ForwardRank','ForwardNullity','EffectiveCondition','MeanRelativeResidualPercent'});
Tests=array2table(B,'VariableNames',{'ReferenceID','SolutionID','MAE','RMSE','RelativeL2Percent'});
end

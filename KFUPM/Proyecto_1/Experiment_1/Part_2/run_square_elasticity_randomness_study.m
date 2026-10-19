function results = run_square_elasticity_randomness_study(Nlevels)
% =========================================================================
% Developed at King Fahd University of Petroleum and Minerals (KFUPM)
% Dhahran, Saudi Arabia -- IRC for Industrial Nuclear Energy
% =========================================================================
% Vertex-based stationary elasticity on [0,1]^2, MATLAB R2017b.
% Mixed boundary conditions are retained:
% Dirichlet on y=0; exact Neumann traction on the remaining three edges.
% Usage: results = run_square_elasticity_randomness_study([100 400 1600]);
% Dense pinv(full(KFF)) can be costly at high node counts.

    clc; close all;
    disp('========================================================================');
    disp('KFUPM -- Vertex-based elasticity: random and regular meshes');
    disp('========================================================================');
    if nargin < 1
        while true
            textN = input('Enter counts [100 400 1600] or finest N >= 30: ','s');
            cleaned = regexprep(textN,'[\[\],;]',' ');
            if ~isempty(regexp(cleaned,'^[0-9eE+\-.\s]+$','once'))
                tokens = regexp(strtrim(cleaned),'\s+','split');
                Nlevels = str2double(tokens);
            else
                Nlevels = [];
            end
            if valid_counts(Nlevels), break; end
            fprintf('Use integer counts >= 30.\n');
        end
    elseif ~valid_counts(Nlevels)
        error('Node counts must be a nonempty real vector of integers >= 30.');
    end
    Nlevels = double(Nlevels(:).');
    if numel(Nlevels)==1
        finest=Nlevels;
        Nlevels=[max(30,round(finest/4)),max(30,round(finest/2)),finest];
    end
    Nlevels=unique(Nlevels);
    lambda=1; mu=1;
    numberOfLevels=numel(Nlevels);
    percentages=linspace(0,100,20);
    numberOfMixes=numel(percentages);
    metricNames={'displacement','strain','stress','gradient', ...
        'gradientDiagonal','gradientOffDiagonal'};
    statisticNames={'WeightedL2','RelativeL2','Maximum','Mean'};
    nMetrics=numel(metricNames);
    values=NaN(numberOfLevels,numberOfMixes,nMetrics,4);
    Nactual=zeros(numberOfLevels,numberOfMixes);
    Nregular=zeros(numberOfLevels,numberOfMixes);
    Nrandom=zeros(numberOfLevels,numberOfMixes);
    hValues=NaN(numberOfLevels,numberOfMixes);
    gradientExactL2=NaN(numberOfLevels,numberOfMixes);
    solverFreeL2=NaN(numberOfLevels,numberOfMixes);
    analyticalFreeL2=NaN(numberOfLevels,numberOfMixes);
    rows=zeros(numberOfLevels*numberOfMixes*nMetrics,11);
    row=0;
    results.parameters.targetNodeCounts=Nlevels;
    results.parameters.lambda=lambda;
    results.parameters.mu=mu;
    results.parameters.makePlots=true;
    results.parameters.useMoorePenrose=true;
    results.parameters.deformationScale=1;
    results.parameters.hDefinition='Maximum unique Delaunay edge length';
    results.parameters.boundaryLoadRule='Square outward normals; two-point Gauss';
    results.parameters.randomSeed=1;
    results.parameters.regularMesh='Cartesian interior, unconstrained Delaunay, square boundary';
    results.parameters.boundaryConditions='Dirichlet bottom; Neumann top, left, right';
    results.parameters.randomPercentages=percentages;
    results.parameters.metricNames=metricNames;
    results.parameters.statisticNames=statisticNames;
    rng(1,'twister');

    for level=1:numberOfLevels
        Ntarget=Nlevels(level);
        Nside=max(2,ceil(round(0.10*Ntarget)/4));
        t=(0:Nside-1)'/Nside;
        boundaryPoints=[t,zeros(Nside,1);ones(Nside,1),t; ...
            1-t,ones(Nside,1);zeros(Nside,1),1-t];
        Nboundary=size(boundaryPoints,1);
        [Pregular,regularInfo]=make_regular_point_set(Ntarget,boundaryPoints);
        regularInterior=Pregular(Nboundary+1:end,:);
        nInterior=size(regularInterior,1);
        fprintf('\nLEVEL %d/%d: target N = %d, interior = %d\n', ...
            level,numberOfLevels,Ntarget,nInterior);
        rng(1000+level,'twister');
        order=randperm(nInterior);
        for mix=1:numberOfMixes
            pct=percentages(mix);
            nRand=round(nInterior*pct/100);
            nReg=nInterior-nRand;
            selectedRegular=regularInterior(order(1:nReg),:);
            rng(100000+1000*level+mix,'twister');
            randomInterior=generate_random_interior(nRand,boundaryPoints, ...
                selectedRegular,regularInfo.gridSpacing);
            P=[boundaryPoints;selectedRegular;randomInterior];
            mesh=prepare_mesh(P);
            mesh.targetNodeCount=Ntarget;
            sol=solve_discrete_problem(mesh,lambda,mu);
            Nactual(level,mix)=size(P,1);
            Nregular(level,mix)=nReg;
            Nrandom(level,mix)=nRand;
            hValues(level,mix)=mesh.h;
            gradientExactL2(level,mix)=sol.errors.exactGradientReconstruction.weightedL2;
            solverFreeL2(level,mix)=sol.residuals.solver.norm2;
            analyticalFreeL2(level,mix)=sol.residuals.analytical.norm2;
            results.levels(level).targetNodeCount=Ntarget;
            results.levels(level).mixtures(mix).randomPercent=pct;
            results.levels(level).mixtures(mix).mesh=mesh;
            results.levels(level).mixtures(mix).solution=sol;
            fprintf('  Random %5.1f%%: N=%d, regular=%d, random=%d, h=%.3e; gradExactL2=%.3e; freeSolverL2=%.3e; freeExactL2=%.3e\n', ...
                pct,size(P,1),nReg,nRand,mesh.h,gradientExactL2(level,mix), ...
                solverFreeL2(level,mix),analyticalFreeL2(level,mix));
            for k=1:nMetrics
                st=sol.errors.(metricNames{k});
                vals=[st.weightedL2,st.relativeWeightedL2,st.maximum,st.mean];
                values(level,mix,k,:)=reshape(vals,1,1,1,4);
                row=row+1;
                rows(row,:)=[Ntarget,size(P,1),pct,nReg,nRand,mesh.h,k,vals];
            end
        end
    end
    results.comparison.values=values;
    results.comparison.actualNodes=Nactual;
    results.comparison.regularInteriorNodes=Nregular;
    results.comparison.randomInteriorNodes=Nrandom;
    results.comparison.h=hValues;
    results.comparison.exactGradientNodalL2=gradientExactL2;
    results.comparison.solverFreeResidualNodalL2=solverFreeL2;
    results.comparison.analyticalFreeResidualNodalL2=analyticalFreeL2;
    metricLabels=metricNames(rows(:,7))'; metricLabels=metricLabels(:);
    results.comparison.table=table(rows(:,1),rows(:,2),rows(:,3), ...
        rows(:,4),rows(:,5),rows(:,6),metricLabels,rows(:,8), ...
        rows(:,9),rows(:,10),rows(:,11), ...
        'VariableNames',{'Ntarget','Nactual','RandomPercent', ...
        'RegularInterior','RandomInterior','h','Metric', ...
        'WeightedL2','RelativeL2','Maximum','Mean'});
    disp(results.comparison.table);
    for statistic=1:4
        create_large_figure(statisticNames{statistic});
        for k=1:nMetrics
            subplot(2,3,k);
            Z=squeeze(values(:,:,k,statistic));
            imagesc(percentages,1:numberOfLevels,Z);
            set(gca,'YTick',1:numberOfLevels,'YTickLabel',Nlevels, ...
                'YDir','normal','XTick',0:10:100);
            xlabel('Random interior points (%)');
            ylabel('Target number of nodes');
            title(strrep(metricNames{k},'gradient','Gradient '));
            colorbar;
        end
    end
    % NEW: one figure with exactly three nodal L2 error maps.
    plot_combined_nodal_L2(percentages,Nlevels,gradientExactL2, ...
        solverFreeL2,analyticalFreeL2);
    nCases=numberOfLevels*numberOfMixes;
    out=zeros(nCases,7); idx=0;
    for level=1:numberOfLevels
        for mix=1:numberOfMixes
            idx=idx+1;
            out(idx,:)=[Nlevels(level),Nactual(level,mix), ...
                percentages(mix),hValues(level,mix), ...
                gradientExactL2(level,mix),solverFreeL2(level,mix), ...
                analyticalFreeL2(level,mix)];
        end
    end
    results.comparison.nodalL2Table=array2table(out, ...
        'VariableNames',{'Ntarget','Nactual','RandomPercent','h', ...
        'ExactGradientNodalL2','SolverFreeResidualNodalL2', ...
        'AnalyticalFreeResidualNodalL2'});
    disp(results.comparison.nodalL2Table);
    save('Randomness_Elasticity_Results.mat','results','-v7.3');
    writetable(results.comparison.table,'Randomness_Elasticity_Comparison.csv');
    writetable(results.comparison.nodalL2Table,'Nodal_L2_Comparison.csv');
    fprintf('\nSaved MAT results and two CSV comparison tables.\n');
end

function plot_combined_nodal_L2(percentages,Nlevels,gradientL2,solverL2,exactL2)
% One new figure, three panels, each showing only a nodal L2 norm.
    create_large_figure('Exact gradient and free residuals: nodal L2');
    names={'Exact displacement: gradient reconstruction L2', ...
           'Numerical solution: free residual L2', ...
           'Exact solution: free residual L2'};
    data={gradientL2,solverL2,exactL2};
    for k=1:3
        subplot(1,3,k);
        Z=data{k};
        imagesc(percentages,1:numel(Nlevels),Z);
        set(gca,'YDir','normal','YTick',1:numel(Nlevels), ...
            'YTickLabel',Nlevels,'XTick',0:20:100,'FontSize',10);
        xlabel('Random interior points (%)');
        ylabel('Target number of nodes');
        title(names{k},'FontSize',11);
        colorbar; axis tight;
    end
end

function R=generate_random_interior(n,boundaryPoints,regularPoints,h)
    R=zeros(n,2);
    if n==0, return; end
    occupied=[boundaryPoints;regularPoints];
    minDistance=0.08*h;
    count=0; trials=0;
    while count<n
        candidate=rand(1,2);
        trials=trials+1;
        distances=sum(bsxfun(@minus,occupied,candidate).^2,2);
        if ~isempty(distances) && min(distances)<minDistance^2
            if mod(trials,20000)==0, minDistance=minDistance*0.8; end
            continue;
        end
        count=count+1;
        R(count,:)=candidate;
        occupied=[occupied;candidate]; %#ok<AGROW>
    end
end

function valid=valid_counts(counts)
    valid=isnumeric(counts)&&isreal(counts)&&isvector(counts)&& ...
        ~isempty(counts)&&all(isfinite(counts(:)))&& ...
        all(counts(:)==fix(counts(:)))&&all(counts(:)>=30);
end

function [P,meta]=make_regular_point_set(N,boundaryPoints)
% Complete Cartesian interior lattice; boundary points remain unchanged.
    if ~isscalar(N)||~isfinite(N)||N~=floor(N)
        error('N must be a finite integer.');
    end
    if size(boundaryPoints,2)~=2||size(boundaryPoints,1)<3|| ...
            any(~isfinite(boundaryPoints(:)))
        error('Invalid boundary points.');
    end
    nb=size(boundaryPoints,1);
    targetInterior=N-nb;
    if targetInterior<1, error('N must exceed boundary count.'); end
    following=boundaryPoints([2:nb,1],:);
    edges=following-boundaryPoints;
    edgeLengths=sqrt(sum(edges.^2,2));
    if any(edgeLengths==0), error('Repeated boundary vertices.'); end
    signedArea=0.5*sum(boundaryPoints(:,1).*following(:,2)- ...
        boundaryPoints(:,2).*following(:,1));
    if signedArea==0, error('Boundary has zero area.'); end
    orientation=sign(signedArea);
    nextEdges=edges([2:nb,1],:);
    turns=orientation*(edges(:,1).*nextEdges(:,2)-edges(:,2).*nextEdges(:,1));
    if any(turns< -1e-12), error('Boundary must be convex.'); end
    [inside,on]=inpolygon(0.5,0.5,boundaryPoints(:,1),boundaryPoints(:,2));
    if ~inside||on, error('Square center must be inside.'); end
    clearanceFraction=0.25;
    h=sqrt(abs(signedArea)/targetInterior);
    interior=regular_lattice_in_polygon(h,boundaryPoints,edges, ...
        edgeLengths,orientation,clearanceFraction);
    count=size(interior,1);
    bestH=h; bestInterior=interior;
    bestDifference=abs(count-targetInterior);
    low=h; high=h;
    if count>targetInterior
        while count>targetInterior
            high=1.5*high;
            interior=regular_lattice_in_polygon(high,boundaryPoints, ...
                edges,edgeLengths,orientation,clearanceFraction);
            count=size(interior,1);
        end
        h=high;
    elseif count<targetInterior
        while count<targetInterior
            low=low/1.5;
            interior=regular_lattice_in_polygon(low,boundaryPoints, ...
                edges,edgeLengths,orientation,clearanceFraction);
            count=size(interior,1);
        end
        h=low;
    end
    if abs(count-targetInterior)<bestDifference
        bestInterior=interior; bestDifference=abs(count-targetInterior); bestH=h;
    end
    for iteration=1:28
        if bestDifference==0||high==low, break; end
        h=0.5*(low+high);
        interior=regular_lattice_in_polygon(h,boundaryPoints,edges, ...
            edgeLengths,orientation,clearanceFraction);
        count=size(interior,1);
        difference=abs(count-targetInterior);
        if difference<bestDifference
            bestH=h; bestInterior=interior; bestDifference=difference;
        end
        if count>=targetInterior, low=h; else, high=h; end
    end
    P=[boundaryPoints;bestInterior];
    meta.Ntarget=N; meta.Nactual=size(P,1);
    meta.Nboundary=nb; meta.Ninterior=size(bestInterior,1);
    meta.gridSpacing=bestH; meta.gridOrigin=[0,0];
    meta.boundaryClearance=clearanceFraction*bestH;
    meta.clearanceFraction=clearanceFraction;
    meta.polygonArea=abs(signedArea);
    [meta.constraints,meta.regularTriangles]=regular_grid_constraints(P,nb,bestH);
    meta.NregularSquares=size(meta.regularTriangles,1)/2;
end

function [constraints,regularTriangles]=regular_grid_constraints(P,Nboundary,spacing)
    boundaryEdges=[(1:Nboundary)',[2:Nboundary,1]'];
    interiorIndices=(Nboundary+1:size(P,1))';
    if isempty(interiorIndices)
        constraints=boundaryEdges; regularTriangles=zeros(0,3); return;
    end
    integerCoordinates=round(P(interiorIndices,:)/spacing);
    minX=min(integerCoordinates(:,1)); minY=min(integerCoordinates(:,2));
    ncolumns=max(integerCoordinates(:,1))-minX+1;
    nrows=max(integerCoordinates(:,2))-minY+1;
    grid=zeros(nrows,ncolumns);
    rows=integerCoordinates(:,2)-minY+1;
    columns=integerCoordinates(:,1)-minX+1;
    grid(sub2ind([nrows,ncolumns],rows,columns))=interiorIndices;
    bottomLeft=grid(1:end-1,1:end-1);
    bottomRight=grid(1:end-1,2:end);
    topLeft=grid(2:end,1:end-1);
    topRight=grid(2:end,2:end);
    fullSquare=bottomLeft>0&bottomRight>0&topLeft>0&topRight>0;
    a=bottomLeft(fullSquare); b=bottomRight(fullSquare);
    c=topLeft(fullSquare); d=topRight(fullSquare);
    a=a(:); b=b(:); c=c(:); d=d(:);
    squareEdges=[a,b;a,c;b,d;c,d;a,d];
    constraints=unique(sort([boundaryEdges;squareEdges],2),'rows');
    regularTriangles=[a,b,d;a,d,c];
end

function interior=regular_lattice_in_polygon(h,boundaryPoints,edges, ...
        edgeLengths,orientation,clearanceFraction)
    x=(ceil(min(boundaryPoints(:,1))/h): ...
        floor(max(boundaryPoints(:,1))/h))*h;
    y=(ceil(min(boundaryPoints(:,2))/h): ...
        floor(max(boundaryPoints(:,2))/h))*h;
    [X,Y]=meshgrid(x,y);
    interior=[X(:),Y(:)];
    clearance=clearanceFraction*h;
    for edge=1:size(boundaryPoints,1)
        dx=interior(:,1)-boundaryPoints(edge,1);
        dy=interior(:,2)-boundaryPoints(edge,2);
        signedDistance=orientation*(edges(edge,1)*dy- ...
            edges(edge,2)*dx)/edgeLengths(edge);
        interior=interior(signedDistance>=clearance,:);
    end
end

function mesh=prepare_mesh(P,constraintEdges)
    n=size(P,1);
    if nargin<2||isempty(constraintEdges)
        DT=delaunayTriangulation(P);
    else
        DT=delaunayTriangulation(P,constraintEdges);
    end
    T=DT.ConnectivityList;
    if isempty(T), error('Triangulation contains no triangles.'); end
    boundaryEdges=freeBoundary(DT);
    isBoundary=false(n,1);
    isBoundary(unique(boundaryEdges(:)))=true;
    tol=1e-12;
    isDirichlet=isBoundary&(abs(P(:,2))<=tol);
    isNeumann=isBoundary&~isDirichlet;
    [V,A,triangleAreas,neumannEdges]=compute_vertex_weights( ...
        P,T,boundaryEdges,isNeumann);
    E=unique(sort([T(:,[1 2]);T(:,[2 3]);T(:,[3 1])],2),'rows');
    adjacency=sparse([E(:,1);E(:,2)],[E(:,2);E(:,1)],1,n,n);
    adjacency=spones(adjacency);
    lengths=sqrt(sum((P(E(:,1),:)-P(E(:,2),:)).^2,2));
    mesh.points=P; mesh.triangles=T; mesh.delaunay=DT;
    mesh.edges=E; mesh.edgeLengths=lengths;
    mesh.h=max(lengths); mesh.hMean=mean(lengths);
    mesh.boundaryEdges=boundaryEdges; mesh.neumannEdges=neumannEdges;
    mesh.isBoundary=isBoundary; mesh.isDirichlet=isDirichlet;
    mesh.isNeumann=isNeumann; mesh.vertexWeights=V;
    mesh.boundaryWeights=A; mesh.triangleAreas=triangleAreas;
    mesh.adjacency=adjacency; mesh.area=sum(triangleAreas);
    mesh.neumannBoundaryLength=sum(A);
end

function [V,A,triangleAreas,neumannEdges]=compute_vertex_weights( ...
        P,T,boundaryEdges,isNeumann) %#ok<INUSD>
    n=size(P,1);
    e1=P(T(:,2),:)-P(T(:,1),:);
    e2=P(T(:,3),:)-P(T(:,1),:);
    triangleAreas=0.5*abs(e1(:,1).*e2(:,2)-e1(:,2).*e2(:,1));
    V=accumarray(T(:),repmat(triangleAreas/3,3,1),[n,1],@sum,0);
    onBottom=abs(P(boundaryEdges(:,1),2))<1e-12& ...
        abs(P(boundaryEdges(:,2),2))<1e-12;
    neumannEdges=boundaryEdges(~onBottom,:);
    A=zeros(n,1);
    for e=1:size(neumannEdges,1)
        vertices=neumannEdges(e,:);
        lengthEdge=norm(P(vertices(2),:)-P(vertices(1),:));
        A(vertices)=A(vertices)+lengthEdge/2;
    end
end

function boundaryLoad=integrate_neumann_load(mesh,lambda,mu)
    P=mesh.points;
    boundaryLoad=zeros(size(P));
    quadraturePoints=0.5+[-1,1]/(2*sqrt(3));
    for e=1:size(mesh.neumannEdges,1)
        vertices=mesh.neumannEdges(e,:);
        a=P(vertices(1),:); b=P(vertices(2),:);
        tangent=b-a; edgeLength=norm(tangent);
        normal=[tangent(2);-tangent(1)]/edgeLength;
        if dot(normal,0.5*(a+b).'-[0.5;0.5])<0
            normal=-normal;
        end
        for q=1:2
            s=quadraturePoints(q);
            sigma=sqrt(3)*(lambda+mu)*eye(2);
            traction=(sigma*normal).';
            boundaryLoad(vertices(1),:)=boundaryLoad(vertices(1),:)+ ...
                (edgeLength/2)*(1-s)*traction;
            boundaryLoad(vertices(2),:)=boundaryLoad(vertices(2),:)+ ...
                (edgeLength/2)*s*traction;
        end
    end
end

function sol=solve_discrete_problem(mesh,lambda,mu)
    P=mesh.points; n=size(P,1);
    K=assemble_global_matrix(P,mesh.triangles,mesh.vertexWeights, ...
        mesh.adjacency,lambda,mu);
    x=P(:,1); y=P(:,2);
    Aexact=[sqrt(3)/2,-1/2;1/2,sqrt(3)/2];
    translation=[0.10,-0.05];
    Uexact=P*Aexact.'+repmat(translation,n,1);
    f=zeros(n,2);
    boundaryLoad=integrate_neumann_load(mesh,lambda,mu);
    bNode=bsxfun(@times,mesh.vertexWeights,f)+boundaryLoad;
    b=reshape(bNode.',[],1);
    D=find(mesh.isDirichlet); F=find(~mesh.isDirichlet);
    dofD=nodes_to_dofs(D); dofF=nodes_to_dofs(F);
    u=zeros(2*n,1);
    u(dofD)=reshape(Uexact(D,:).',[],1);
    KFF=K(dofF,dofF);
    rhs=b(dofF)-K(dofF,dofD)*u(dofD);
    u(dofF)=pinv(full(KFF))*rhs;
    U=reshape(u,2,n).';
    G=reconstruct_nodal_gradients(P,U,mesh.adjacency);
    Gexact=repmat(Aexact,1,1,n);
    strain=0.5*(G+permute(G,[2,1,3]));
    exactStrain=0.5*(Gexact+permute(Gexact,[2,1,3]));
    stress=2*mu*strain;
    traceStrain=strain(1,1,:)+strain(2,2,:);
    stress(1,1,:)=stress(1,1,:)+lambda*traceStrain;
    stress(2,2,:)=stress(2,2,:)+lambda*traceStrain;
    exactStress=repmat(sqrt(3)*(lambda+mu)*eye(2),1,1,n);
    displacementError=U-Uexact;
    strainError=strain-exactStrain;
    stressError=stress-exactStress;
    displacementMagnitude=sqrt(sum(displacementError.^2,2));
    strainMagnitude=tensor_nodal_norm(strainError);
    stressMagnitude=tensor_nodal_norm(stressError);
    sol.errors.displacement=error_statistics(displacementMagnitude, ...
        sqrt(sum(Uexact.^2,2)),mesh.vertexWeights,F,mesh.isBoundary);
    sol.errors.strain=error_statistics(strainMagnitude, ...
        tensor_nodal_norm(exactStrain),mesh.vertexWeights,F,mesh.isBoundary);
    sol.errors.stress=error_statistics(stressMagnitude, ...
        tensor_nodal_norm(exactStress),mesh.vertexWeights,F,mesh.isBoundary);
    residual=K*u-b;
    uExactVector=reshape(Uexact.',[],1);
    exactResidual=K*uExactVector-b;
    sol.residuals.solver=residual_statistics(residual,dofF,F,rhs,n);
    sol.residuals.analytical=residual_statistics(exactResidual,dofF,F,rhs,n);
    GfromExact=reconstruct_nodal_gradients(P,Uexact,mesh.adjacency);
    exactReconstructionError=GfromExact-Gexact;
    exactReconstructionMagnitude=tensor_nodal_norm(exactReconstructionError);
    sol.exactSampleReconstructionGradient=GfromExact;
    sol.exactSampleReconstructionTensorError=exactReconstructionError;
    sol.exactSampleReconstructionError=exactReconstructionMagnitude;
    sol.errors.exactGradientReconstruction=error_statistics( ...
        exactReconstructionMagnitude,tensor_nodal_norm(Gexact), ...
        mesh.vertexWeights,F,mesh.isBoundary);
    gradientError=G-Gexact;
    e11=reshape(gradientError(1,1,:),n,1);
    e12=reshape(gradientError(1,2,:),n,1);
    e21=reshape(gradientError(2,1,:),n,1);
    e22=reshape(gradientError(2,2,:),n,1);
    diagonalError=sqrt(e11.^2+e22.^2);
    offDiagonalError=sqrt(e12.^2+e21.^2);
    fullGradientError=sqrt(diagonalError.^2+offDiagonalError.^2);
    exactDiagonalMagnitude=sqrt(reshape(Gexact(1,1,:),n,1).^2+ ...
        reshape(Gexact(2,2,:),n,1).^2);
    exactOffDiagonalMagnitude=sqrt(reshape(Gexact(1,2,:),n,1).^2+ ...
        reshape(Gexact(2,1,:),n,1).^2);
    sol.errors.gradient=error_statistics(fullGradientError, ...
        tensor_nodal_norm(Gexact),mesh.vertexWeights,F,mesh.isBoundary);
    sol.errors.gradientDiagonal=error_statistics(diagonalError, ...
        exactDiagonalMagnitude,mesh.vertexWeights,F,mesh.isBoundary);
    sol.errors.gradientOffDiagonal=error_statistics(offDiagonalError, ...
        exactOffDiagonalMagnitude,mesh.vertexWeights,F,mesh.isBoundary);
    componentErrors=[e11,e22,e12,e21];
    exactComponents=[reshape(Gexact(1,1,:),n,1), ...
        reshape(Gexact(2,2,:),n,1), ...
        reshape(Gexact(1,2,:),n,1),reshape(Gexact(2,1,:),n,1)];
    componentMean=mean(abs(componentErrors),1).';
    componentMax=max(abs(componentErrors),[],1).';
    componentL2=sqrt(sum(bsxfun(@times,mesh.vertexWeights, ...
        componentErrors.^2),1)).';
    exactComponentL2=sqrt(sum(bsxfun(@times,mesh.vertexWeights, ...
        exactComponents.^2),1)).';
    componentRelativeL2=zeros(4,1);
    for component=1:4
        componentRelativeL2(component)=safe_ratio( ...
            componentL2(component),exactComponentL2(component));
    end
    componentLabels={'G11 = du1/dx';'G22 = du2/dy'; ...
        'G12 = du1/dy';'G21 = du2/dx'};
    sol.gradientComponentOrder={'G11','G22','G12','G21'};
    sol.gradientComponentErrors=componentErrors;
    sol.gradientComponentErrorTable=table(componentLabels,componentMean, ...
        componentMax,componentL2,componentRelativeL2, ...
        'VariableNames',{'Component','MeanAbsolute','MaxAbsolute', ...
        'WeightedL2','RelativeL2'});
    groupNames={'Diagonal';'Off-diagonal';'Full gradient'};
    groupFields={'gradientDiagonal','gradientOffDiagonal','gradient'};
    groupValues=zeros(3,4);
    for group=1:3
        stats=sol.errors.(groupFields{group});
        groupValues(group,:)=[stats.mean,stats.maximum, ...
            stats.weightedL2,stats.relativeWeightedL2];
    end
    sol.gradientGroupedErrorTable=table(groupNames,groupValues(:,1), ...
        groupValues(:,2),groupValues(:,3),groupValues(:,4), ...
        'VariableNames',{'GradientPart','MeanNodal','MaxNodal', ...
        'WeightedL2','RelativeL2'});
    sol.K=K; sol.load=b; sol.bodyForce=f;
    sol.boundaryTractionLoad=boundaryLoad;
    sol.analyticalSquareTraction=sqrt(3)*(lambda+mu)* ...
        [double(abs(x-1)<1e-12)-double(abs(x)<1e-12), ...
         double(abs(y-1)<1e-12)-double(abs(y)<1e-12)];
    sol.dirichletData=Uexact;
    sol.nodalDisplacement=U; sol.exactDisplacement=Uexact;
    sol.analyticalDeformation=P+Uexact;
    sol.discreteDeformation=P+U;
    sol.discreteStrain=strain; sol.exactStrain=exactStrain;
    sol.strainError=strainError; sol.nodalStrainError=strainMagnitude;
    sol.discreteStress=stress; sol.exactStress=exactStress;
    sol.stressError=stressError; sol.nodalStressError=stressMagnitude;
    sol.nodalError=displacementError;
    sol.nodalErrorMagnitude=displacementMagnitude;
    sol.nodalErrorMagnitudeMean=sol.errors.displacement.mean;
    sol.maxNodalError=sol.errors.displacement.maximum;
    sol.maxNodalStrainError=sol.errors.strain.maximum;
    sol.maxNodalStressError=sol.errors.stress.maximum;
    sol.weightedL2Error=sol.errors.displacement.weightedL2;
    sol.relativeWeightedL2Error=sol.errors.displacement.relativeWeightedL2;
    sol.dirichletError=max(displacementMagnitude(D));
    sol.freeResidual=sol.residuals.solver.relativeNorm2;
    sol.dirichletVertices=D; sol.freeVertices=F;
    sol.dirichletConstraintError=max(displacementMagnitude(D));
    sol.prescribedDirichletDeformation=P(D,:)+Uexact(D,:);
    sol.discreteGradient=G; sol.exactGradient=Gexact;
    sol.gradientError=gradientError;
    sol.nodalGradientError=fullGradientError;
    sol.nodalDiagonalGradientError=diagonalError;
    sol.nodalOffDiagonalGradientError=offDiagonalError;
    sol.meanGradientError=mean(fullGradientError);
    sol.meanDiagonalGradientError=mean(diagonalError);
    sol.meanOffDiagonalGradientError=mean(offDiagonalError);
    sol.gradientComponentMeanAbsoluteError= ...
        [mean(abs(e11)),mean(abs(e12));mean(abs(e21)),mean(abs(e22))];
end

function norms=tensor_nodal_norm(tensor)
    norms=sqrt(sum(reshape(tensor,4,[]).^2,1)).';
end

function stats=error_statistics(errors,exactMagnitudes,V,F,isBoundary)
    stats.nodal=errors;
    stats.maximum=max(errors);
    stats.maximumFree=max(errors(F));
    stats.maximumInterior=max(errors(~isBoundary));
    stats.maximumBoundary=max(errors(isBoundary));
    stats.mean=mean(errors);
    stats.weightedL2=sqrt(sum(V.*errors.^2));
    stats.exactWeightedL2=sqrt(sum(V.*exactMagnitudes.^2));
    stats.relativeWeightedL2=safe_ratio(stats.weightedL2,stats.exactWeightedL2);
end

function stats=residual_statistics(residual,dofF,F,rhs,n)
    nodal=reshape(residual,2,n).';
    free=residual(dofF);
    stats.freeVector=free;
    stats.freeVertices=F;
    stats.freeNodalVectors=nodal(F,:);
    stats.freeNodalMagnitudes=sqrt(sum(nodal(F,:).^2,2));
    stats.nodalMagnitudes=NaN(n,1);
    stats.nodalMagnitudes(F)=stats.freeNodalMagnitudes;
    stats.norm2=norm(free);
    stats.relativeNorm2=safe_ratio(stats.norm2,norm(rhs));
    stats.maxNodal=max(stats.freeNodalMagnitudes);
end

function ratio=safe_ratio(numerator,denominator)
    if denominator>0
        ratio=numerator/denominator;
    elseif numerator==0
        ratio=0;
    else
        ratio=NaN;
    end
end

function K=assemble_global_matrix(P,T,V,adjacency,lambda,mu) %#ok<INUSD>
% Original vertex-based assembly is retained without modification.
    n=size(P,1);
    I2=eye(2);
    rowParts=cell(n,1); colParts=cell(n,1); valParts=cell(n,1);
    for j=1:n
        [localVertices,localP]=local_reconstruction(P,adjacency,j);
        nlocal=numel(localVertices);
        numberOfEntries=4*nlocal*nlocal;
        I=zeros(numberOfEntries,1);
        J=zeros(numberOfEntries,1);
        S=zeros(numberOfEntries,1);
        counter=0;
        for a=1:nlocal
            p_i=localP(a,:);
            dofI=[2*localVertices(a)-1,2*localVertices(a)];
            for q=1:nlocal
                p_q=localP(q,:);
                dofQ=[2*localVertices(q)-1,2*localVertices(q)];
                block=mu*(p_i*p_q.')*I2+ ...
                    mu*(p_q.')*p_i+lambda*(p_i.')*p_q;
                block=V(j)*block;
                for r=1:2
                    for c=1:2
                        counter=counter+1;
                        I(counter)=dofI(r);
                        J(counter)=dofQ(c);
                        S(counter)=block(r,c);
                    end
                end
            end
        end
        rowParts{j}=I; colParts{j}=J; valParts{j}=S;
    end
    I=vertcat(rowParts{:});
    J=vertcat(colParts{:});
    S=vertcat(valParts{:});
    K=sparse(I,J,S,2*n,2*n);
    K=0.5*(K+K.');
end

function [localVertices,localP]=local_reconstruction(P,adjacency,j)
    neighbours=find(adjacency(:,j));
    differences=P(neighbours,:)-repmat(P(j,:),numel(neighbours),1);
    C=differences.'*differences;
    R=differences*pinv(C);
    localVertices=[neighbours;j];
    localP=[R;-sum(R,1)];
end

function G=reconstruct_nodal_gradients(P,U,adjacency)
    n=size(P,1);
    G=zeros(2,2,n);
    for j=1:n
        [localVertices,localP]=local_reconstruction(P,adjacency,j);
        G(:,:,j)=U(localVertices,:).'*localP;
    end
end

function dof=nodes_to_dofs(nodes)
    nodes=nodes(:);
    dof=reshape([2*nodes-1,2*nodes].',[],1);
end

function create_large_figure(name)
    figure('Color','w','Name',name,'NumberTitle','off', ...
        'WindowStyle','normal','Units','normalized', ...
        'OuterPosition',[0.01 0.04 0.98 0.92]);
end

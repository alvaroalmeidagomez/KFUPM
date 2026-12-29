function Results = elasticity_square_validation(N, opts)
% ELASTICITY_SQUARE_VALIDATION   Vertex model vs. conforming finite elements.
% MATLAB R2017b. The inverse problem requires Optimization Toolbox (quadprog).
%   elasticity_square_validation                 % prompt for the second N
%   R = elasticity_square_validation(400);       % complete patterns, at least 400 vertices
%   elasticity_square_validation('replot',struct('testIndex',7));
%   elasticity_square_validation('selftest');    % mesh and FE verification
% The two models use identical vertices, cells, material and physical loads.
% Main output: Folder_2/main_results.csv and four Figure 5 comparisons.
% The full numerical tables go to Folder_2/appendix and paper_update.zip.
% Rows of R.mesh correspond to four families; columns are base and refined meshes.
% Uniform mode preserves repeated patterns and may exceed requested counts.
%
% King Fahd University of Petroleum and Minerals (KFUPM)
% Interdisciplinary Research Center for Industrial Nuclear Energy
% Dhahran, Saudi Arabia

    if nargin < 1, N = []; end
    if nargin < 2, opts = struct(); end
    opts = settings(opts);
    oldState = rng;
    restoreState = onCleanup(@() rng(oldState)); %#ok<NASGU>
    families = {'Diagonal','Cartesian','Hexagonal','Circular'};
    root = opts.outputDir;
    extra = fullfile(root,'appendix');
    file = fullfile(root,'results.mat');

    if ischar(N) && strcmpi(N,'selftest')
        verify_correlations();
        verify_fem(families);
        Results = true;
        return
    end
    if ischar(N) && strcmpi(N,'replot')
        assert(exist(file,'file') == 2,'Run the experiment before using replot.');
        saved = load(file,'Results');
        Results = saved.Results;
        assert(isequal(Results.families,families) && isequal(size(Results.mesh),[4 2]), ...
            'Invalid results file.');
        if isempty(opts.testIndex), opts.testIndex = Results.testIndex; end
        Results.testIndex = opts.testIndex;
        for k=1:numel(Results.mesh)
            Results.mesh{k}=restore_correlations(Results.mesh{k},Results.fields);
        end
    else
        if isempty(N), N = read_vertex_count(); end
        validateattributes(N,{'numeric'},{'real','scalar','finite','integer','>',100,'<',flintmax});
        N = double(N);
        if isempty(opts.testIndex), opts.testIndex = 1; end
        assert(exist('quadprog','file') ~= 0,'This calculation requires Optimization Toolbox.');
        fields = experiment_fields();
        Results.families = families;
        Results.counts = [100 N];
        Results.meshMode = opts.meshMode;
        Results.testIndex = opts.testIndex;
        Results.fields = fields;
        Results.mesh = cell(numel(families),2);
        for k = 1:numel(families)
            for level = 1:2
                requested = Results.counts(level);
                effective = requested;
                if strcmp(opts.meshMode,'uniform') && level==2
                    effective = max(requested,Results.mesh{k,1}.N+1);
                end
                G = build_mesh(families{k},effective,opts.meshMode);
                G.Nrequested = requested;
                Results.mesh{k,level} = run_case(G,fields);
            end
            assert(Results.mesh{k,2}.N > Results.mesh{k,1}.N, ...
                'The requested vertex count must exceed the base count.');
        end
    end
    if ~exist(root,'dir'), mkdir(root); end
    if ~exist(extra,'dir'), mkdir(extra); end
    Results.summary = summary_data(Results);
    Results.correlationColumns = {'PearsonX','PearsonY','MeanXY','PearsonMagnitude'};
    write_tables(Results.summary,extra);
    Results.main = write_statistics(Results,root,extra);
    % Save the full numerical solution before exporting the figures.
    if ~ischar(N)
        tmp = [tempname(root) '.mat'];
        save(tmp,'Results','-v7');
        movefile(tmp,file,'f');
    end
    print_main(Results.main,Results.testIndex);
    save_review_bundle(Results,root,extra);
    write_pointwise_tables(Results,extra);
    if opts.makeFigures
        plot_results(Results,opts);
    end
end

function opts = settings(opts)
    defaults = struct('meshMode','uniform','testIndex',[], ...
        'outputDir',fullfile(pwd,'Folder_2'), ...
        'makeFigures',true,'showFigures',true,'saveFig',true,'dpi',300);
    assert(isstruct(opts) && isscalar(opts),'Options must be a scalar structure.');
    keys = fieldnames(opts);
    for k = 1:numel(keys)
        assert(isfield(defaults,keys{k}),'Unknown option %s.',keys{k});
        defaults.(keys{k}) = opts.(keys{k});
    end
    opts = defaults;
    assert(ischar(opts.meshMode) && any(strcmp(opts.meshMode,{'uniform','exact','original'})), ...
        'Choose meshMode = ''uniform'', ''exact'' or ''original''.');
    if ~isempty(opts.testIndex)
        validateattributes(opts.testIndex,{'numeric'},{'scalar','real','integer','>=',1,'<=',20});
    end
    validateattributes(opts.dpi,{'numeric'},{'real','finite','scalar','integer','positive'});
    assert(ischar(opts.outputDir) && ~isempty(opts.outputDir),'Invalid output folder.');
end

function N = read_vertex_count()
    while true
        raw = strtrim(input('Enter the number of vertices for the second mesh (> 100)  ','s'));
        if ~isempty(regexp(raw,'^[0-9]+$','once'))
            N = str2double(raw);
            if isfinite(N) && N > 100 && N < flintmax && N == fix(N), return; end
        end
        fprintf('Please enter an integer greater than 100.\n');
    end
end

function F = experiment_fields()
    % Same random draws, polynomial space and split as in the square example.
    rng(42,'twister');
    [a,b] = ndgrid(0:3,1:4);
    ex = [a(:) b(:)];
    F.ex = ex(sum(ex,2)<=5,:);
    nm = size(F.ex,1);
    amplitude = 10.^(-3 + 6*rand(120,1));
    F.coeff = zeros(nm,2,120);
    for s = 1:120
        F.coeff(:,:,s) = amplitude(s)*randn(nm,2);
    end
    order = randperm(120);
    F.train = order(1:50);
    F.test = order(101:120);
    F.sizes = [30 50];
    F.noise = [0 5 10];
    F.repeats = [1 3 3];
    F.noiseState = rng;
    assert(isempty(intersect(F.train,F.test)) && numel(unique(F.test))==20, ...
        'Inconsistent split of training and test fields.');
end

function G = run_case(G,F)
    nt = numel(F.test);
    m = max(F.sizes);
    N = G.N;
    G.sizes = F.sizes;
    G.noise = F.noise;
    G.repeats = F.repeats;
    G.test = F.test;
    terms = F.coeff(:,:,[F.train F.test]);
    U = displacement(G.P,F.ex,terms);
    force = body_force(G.P,F.ex,terms);
    tr = traction(G.P,boundary_normals(G),F.ex,terms);
    assert(all(all(U(G.fixed,:)==0)),'The bottom must be fixed.');

    % One FE assembly and one factorization for the entire set of 20 loads.
    % No noisy fields, fitted weights or exact interior values enter this solve.
    idx = m+(1:nt);
    G.exact = U(:,idx);
    G.FEM.U = solve_fem(G,F.ex,F.coeff(:,:,F.test));
    [a,b] = errors_on_interior(G,G.FEM.U);
    G.FEM.testCorrelation = field_correlations(G,G.FEM.U);
    G.FEM.testMAE = a;
    G.FEM.testRelativePercent = b;
    G.FEM.MAE = mean(a);
    G.FEM.MREpercent = mean(b);
    G.FEM.singleTestMAE = a;
    G.FEM.singleTestMREpercent = b;

    % The original inverse problem. Enforce sum(V)=1, sum(A)=3, V,A >= 0.
    L = N+numel(G.J);
    H = sparse([ones(1,N) 2*ones(1,L-N)],1:L,ones(1,L),2,L);
    w0 = [ones(N,1)/N; 3*ones(L-N,1)/(L-N)];
    op = vertex_operator(G);
    if exist('OCTAVE_VERSION','builtin')
        qpOpts = optimset('Display','off','MaxIter',1000);
    else
        qpOpts = optimoptions('quadprog','Algorithm','interior-point-convex','Display','off');
    end
    M0 = cell(m,1);
    for s = 1:m
        M0{s} = equilibrium(op,G,U(:,s),force(:,s),tr(:,s));
    end

    % A missing entry means that the repeat was not run (zero noise).
    dims = [numel(F.sizes),numel(F.noise),max(F.repeats)];
    G.weights = nan([L dims]);
    % Indices are load, correlation metric, training size, noise and repeat.
    G.testCorrelation = nan([nt 4 dims]);
    G.testMAE = nan([nt dims]);
    G.testRelativePercent = nan([nt dims]);
    G.proposedU = zeros(2*N,nt,numel(F.sizes));
    rng(F.noiseState);
    for r = 1:max(F.repeats)
        Z = randn(2*N,m);
        Z(G.fixed,:) = 0;
        M1 = cell(m,1);
        for s = 1:m
            Z(:,s) = Z(:,s)*norm(U(:,s))/norm(Z(:,s));
            M1{s} = equilibrium(op,G,Z(:,s),[],[]);
        end
        for p = 1:numel(F.noise)
            if r > F.repeats(p), continue; end
            eta = F.noise(p)/100;
            Q = sparse(L,L);
            for s = 1:m
                M = M0{s}+eta*M1{s};
                Q = Q+M'*M;
                i = find(F.sizes==s,1);
                if isempty(i), continue; end
                R = (Q+Q')/(2*s);
                w = recover_weights(R,H,w0,qpOpts,G,s,F.noise(p),r);
                pred = solve_discrete(op,G,w,force(:,idx),tr(:,idx));
                [a,b] = errors_on_interior(G,pred);
                G.weights(:,i,p,r) = w;
                G.testCorrelation(:,:,i,p,r) = field_correlations(G,pred);
                G.testMAE(:,i,p,r) = a;
                G.testRelativePercent(:,i,p,r) = b;
                if p==1
                    G.proposedU(:,:,i) = pred;
                end
            end
        end
    end

    % Average first over the 20 test loads, then over independent fits.
    G.MAE = zeros(dims(1:2));
    G.MREpercent = G.MAE;
    G.MSEV = G.MAE; G.MSEA = G.MAE;
    G.MAPEV = G.MAE; G.MAPEA = G.MAE;
    for i = 1:numel(F.sizes)
        for p = 1:numel(F.noise)
            rr = 1:F.repeats(p);
            a = G.testMAE(:,i,p,rr);
            b = G.testRelativePercent(:,i,p,rr);
            G.MAE(i,p) = mean(a(:));
            G.MREpercent(i,p) = mean(b(:));
            % Retain only the data needed by the original weight figures.
            v = G.weights(1:N,i,p,rr)-1/N;
            d = G.weights(N+1:end,i,p,rr)-3/numel(G.J);
            G.MSEV(i,p) = mean(v(:).^2);
            G.MSEA(i,p) = mean(d(:).^2);
            G.MAPEV(i,p) = 100*N*mean(abs(v(:)));
            G.MAPEA(i,p) = (100*numel(G.J)/3)*mean(abs(d(:)));
        end
    end
end

function [mae,rel] = errors_on_interior(G,U)
    % Per-test MAE: arithmetic mean of nodal Euclidean errors.
    % Per-test MRE: relative interior L2 error, in percent.
    % Reported ensemble errors are arithmetic means of these per-test values.
    assert(isequal(size(U),size(G.exact)) && all(isfinite(U(:))) && ...
        all(all(U(G.fixed,:)==0)),'Invalid displacement field.');
    ref = G.exact(G.interiorDofs,:);
    d = U(G.interiorDofs,:)-ref;
    e = hypot(d(1:2:end,:),d(2:2:end,:));
    den = sqrt(sum(ref.^2,1));
    assert(all(den>0),'A relative error has a zero reference norm.');
    mae = mean(e,1)';
    rel = (100*sqrt(sum(d.^2,1))./den)';
    assert(all(isfinite(mae)) && all(isfinite(rel)),'Nonfinite errors.');
end

function u = displacement(P,ex,C)
    V = monomial(P,ex,[0 0]);
    [a,b] = components(C);
    u = interleave(V*a,V*b);
end

function f = body_force(P,ex,C)
    % lambda = mu = 1, f = -Delta u - 2 grad(div u).
    [a,b] = components(C);
    xx = monomial(P,ex,[2 0]);
    xy = monomial(P,ex,[1 1]);
    yy = monomial(P,ex,[0 2]);
    f = interleave(-(3*xx+yy)*a-2*xy*b, -(xx+3*yy)*b-2*xy*a);
end

function t = traction(P,n,ex,C)
    % Evaluate sigma(u)*n. In the FE integral, n is the normal of ONE edge.
    [a,b] = components(C);
    dx = monomial(P,ex,[1 0]);
    dy = monomial(P,ex,[0 1]);
    ux = dx*a;
    vy = dy*b;
    shear = dy*a+dx*b;
    tx = bsxfun(@times,3*ux+vy,n(:,1))+bsxfun(@times,shear,n(:,2));
    ty = bsxfun(@times,shear,n(:,1))+bsxfun(@times,ux+3*vy,n(:,2));
    t = interleave(tx,ty);
end

function [a,b] = components(C)
    a = reshape(C(:,1,:),size(C,1),[]);
    b = reshape(C(:,2,:),size(C,1),[]);
end

function u = interleave(x,y)
    u = zeros(2*size(x,1),size(x,2));
    u(1:2:end,:) = x;
    u(2:2:end,:) = y;
end

function M = monomial(P,ex,d)
    M = ones(size(P,1),size(ex,1));
    for k = 1:2
        a = ex(:,k);
        factor = ones(size(a));
        for j = 0:d(k)-1
            factor = factor.*(a-j);
        end
        M = M.*bsxfun(@times,bsxfun(@power,P(:,k),max(a-d(k),0)'),factor');
    end
end

function K = elastic_form(gradient)
    % Engineering strain [epsilon_xx, epsilon_yy, 2*epsilon_xy].
    B = zeros(3,2*size(gradient,2));
    B(1,1:2:end) = gradient(1,:);
    B(2,2:2:end) = gradient(2,:);
    B(3,1:2:end) = gradient(2,:);
    B(3,2:2:end) = gradient(1,:);
    K = B'*[3 1 0; 1 3 0; 0 0 1]*B;
end

function ids = dofs(v)
    ids = reshape([2*v(:)-1 2*v(:)]',[],1);
end

function [edges,n,len] = neumann_edges(G)
    edges = G.B;
    edges(G.P(edges(:,1),2)==0 & G.P(edges(:,2),2)==0,:) = [];
    a = G.P(edges(:,1),:);
    b = G.P(edges(:,2),:);
    tangent = b-a;
    len = hypot(tangent(:,1),tangent(:,2));
    n = bsxfun(@rdivide,[tangent(:,2) -tangent(:,1)],len);
    reverse = sum(n.*((a+b)/2-0.5),2)<0;
    n(reverse,:) = -n(reverse,:);
    assert(abs(sum(len)-3)<1e-10 && all(sum(n.*((a+b)/2-0.5),2)>0), ...
        'Invalid Neumann length or orientation.');
end

function normal = boundary_normals(G)
    % Vertex quadrature in the paper. Split only among free endpoints.
    [edges,n,len] = neumann_edges(G);
    normal = zeros(G.N,2);
    lengths = zeros(G.N,1);
    for k = 1:size(edges,1)
        v = setdiff(edges(k,:),G.D);
        d = len(k)/numel(v);
        normal(v,:) = normal(v,:)+repmat(n(k,:)*d,numel(v),1);
        lengths(v) = lengths(v)+d;
    end
    assert(all(lengths(G.J)>0) && abs(sum(lengths)-3)<1e-10, ...
        'Invalid boundary quadrature.');
    normal(G.J,:) = bsxfun(@rdivide,normal(G.J,:),lengths(G.J));
end

function op = vertex_operator(G)
    % One least-squares gradient per vertex, using the original edges only.
    N = G.N;
    v = [G.E(:,1);G.E(:,2)];
    u = [G.E(:,2);G.E(:,1)];
    A = sparse(v,u,ones(size(v)),N,N);
    count = 4*sum((full(sum(A,1))+1).^2);
    row = zeros(count,1); col = row; owner = row; val = row;
    last = 0;
    for j = 1:N
        ids = find(A(:,j));
        offset = bsxfun(@minus,G.P(ids,:),G.P(j,:));
        assert(rank(offset)==2,'Collinear neighbors at vertex %d.',j);
        grad = pinv(offset);
        grad = [-sum(grad,2) grad];
        ids = [j;ids];
        assert(norm(grad*G.P(ids,:)-eye(2),inf)<1e-9 && ...
            norm(sum(grad,2),inf)<1e-9,'Inconsistent vertex gradient.');
        K = elastic_form(grad);
        d = dofs(ids);
        [ii,jj] = ndgrid(d,d);
        q = last+(1:numel(K));
        row(q) = ii(:);
        col(q) = jj(:);
        owner(q) = j;
        val(q) = K(:);
        last = last+numel(K);
    end
    op.row = row;
    op.col = col;
    op.owner = owner;
    op.val = val;
    op.tractionDofs = dofs(G.J);
    op.loadRows = [(1:2*N)';op.tractionDofs];
    op.loadColumns = kron((1:(N+numel(G.J)))',ones(2,1));
end

function M = equilibrium(op,G,u,f,t)
    % Column j is the action of the j-th local form minus the j-th load.
    n = 2*G.N;
    L = G.N+numel(G.J);
    M = sparse(op.row,op.owner,op.val.*u(op.col),n,L);
    if ~isempty(f)
        M = M-sparse(op.loadRows,op.loadColumns,[f;t(op.tractionDofs)],n,L);
    end
    M = M(G.free,:);
end

function w = recover_weights(R,H,w0,options,G,m,noise,r)
    % Multiplying the objective by a positive scalar preserves its minimizers.
    B = (2/max(norm(R,'fro'),eps))*R;
    zero = zeros(size(w0));
    target = [1;3];
    if exist('OCTAVE_VERSION','builtin')
        % Octave's optim package uses a dense active-set implementation.
        B = full(B);
        H = full(H);
    end
    [w,~,flag] = quadprog(B,zero,[],[],H,target,zero,[],w0,options);
    if flag<=0 || isempty(w)
        error('quadprog failed on %s N=%d, m=%d, noise=%g%%, repeat=%d (flag %d).', ...
            G.shapeName,G.N,m,noise,r,flag);
    end
    assert(all(isfinite(w)) && norm(H*w-target,inf)<1e-6 && min(w)>-1e-7, ...
        'Invalid domain or boundary weights.');
end

function U = solve_discrete(op,G,w,f,t)
    % Assemble the fitted vertex model and solve all twenty right-hand sides.
    n = 2*G.N;
    S = sparse(op.row,op.col,op.val.*w(op.owner),n,n);
    area = kron(w(1:G.N),ones(2,1));
    bnd = zeros(G.N,1);
    bnd(G.J) = w(G.N+1:end);
    load = bsxfun(@times,area,f)+bsxfun(@times,kron(bnd,ones(2,1)),t);
    U = solve_free(G,S,load,false);
end

function U = solve_free(G,S,load,isFEM)
    U = zeros(size(load));
    A = S(G.free,G.free);
    A = (A+A')/2;
    b = load(G.free,:);
    order = symamd(A);
    [L,flag] = chol(A(order,order),'lower');
    if flag==0 && min(diag(L))^2 > size(A,1)*eps(norm(A,1))
        U(G.free(order),:) = L'\(L\b(order,:));
    else
        % Preserve the minimum-norm convention for singular vertex systems.
        assert(~isFEM,'Singular FE system. Check the mesh and fixed side.');
        [V,D] = eig(full(A));
        d = diag(D);
        tol = size(A,1)*eps(max(abs(d)));
        keep = d>tol;
        assert(min(d)>=-tol && any(keep),'Invalid vertex system.');
        U(G.free,:) = V(:,keep)*bsxfun(@rdivide,V(:,keep)'*b,d(keep));
    end
    assert(all(isfinite(U(:))),'Nonfinite solution.');
    if isFEM
        e = A*U(G.free,:)-b;
        rel = sqrt(sum(e.^2,1))./max(sqrt(sum(b.^2,1)),realmin);
        assert(all(rel<1e-8),'Large residual in the finite element solve.');
    end
end

function [U,K,load] = solve_fem(G,ex,C)
    % Conforming P1 triangles and isoparametric Q1 quadrilaterals.
    % Both have a linear trace, so they match on every shared edge.
    % No element is split and no auxiliary vertices are introduced here.
    N = G.N;
    sides = cellfun(@numel,G.T);
    [z,w] = gauss01();
    [Nt,Dt,wt] = reference_rule(3,z,w);
    [Nq,Dq,wq] = reference_rule(4,z,w);
    nz = sum((2*sides).^2);
    I = zeros(nz,1); J = I; V = I;
    load = zeros(2*N,size(C,3));
    last = 0;
    for nv = 3:4
        cells = find(sides==nv);
        if isempty(cells), continue; end
        if nv==3
            phi = Nt; grad = Dt; weights = wt;
        else
            phi = Nq; grad = Dq; weights = wq;
        end
        nq = numel(weights);
        nc = numel(cells);
        points = zeros(nq*nc,2);
        vertices = zeros(nv*nq*nc,1);
        factors = vertices;
        for c = 1:nc
            cellID = cells(c);
            v = G.T{cellID};
            X = G.P(v,:);
            d = dofs(v);
            Ke = zeros(2*nv);
            q = (c-1)*nq+(1:nq);
            points(q,:) = phi*X;
            dA = zeros(nq,1);
            for g = 1:nq
                % Rows of Jmap are the two reference derivatives of (x,y).
                Jmap = grad(:,:,g)*X;
                jac = det(Jmap);
                assert(jac>0,'Nonpositive element Jacobian in cell %d.',cellID);
                dA(g) = weights(g)*jac;
                gradXY = Jmap\grad(:,:,g);
                Ke = Ke+dA(g)*elastic_form(gradXY);
            end
            assert(abs(sum(dA)-G.cellAreas(cellID))<1e-11, ...
                'The FE mapping does not reproduce the cell area.');
            [ii,jj] = ndgrid(d,d);
            range = last+(1:numel(Ke));
            I(range) = ii(:); J(range) = jj(:); V(range) = Ke(:);
            last = last+numel(Ke);
            range = (c-1)*nv*nq+(1:nv*nq);
            vertices(range) = repmat(v(:),nq,1);
            factors(range) = reshape(bsxfun(@times,phi,dA)',[],1);
        end
        pointID = kron((1:nq*nc)',ones(nv,1));
        W = sparse(vertices,pointID,factors,N,nq*nc);
        % Integrate body forces evaluated at physical quadrature points.
        load = load+integrate_load(W,points,[],ex,C);
    end
    assert(last==nz,'Incomplete FE assembly.');
    K = sparse(I,J,V,2*N,2*N);

    % Integrate on each of the three Neumann sides, with its own normal.
    % Include the full first/last edge even when an endpoint is constrained.
    [edges,n,len] = neumann_edges(G);
    for g = 1:numel(z)
        phi = [1-z(g) z(g)];
        points = phi(1)*G.P(edges(:,1),:)+phi(2)*G.P(edges(:,2),:);
        W = sparse(edges(:),repmat((1:numel(len))',2,1), ...
            reshape(w(g)*len*phi,[],1),N,numel(len));
        load = load+integrate_load(W,points,n,ex,C);
    end
    U = solve_free(G,K,load,true);
end

function L = integrate_load(W,P,n,ex,C)
    % Chunk evaluation to limit peak storage for the twenty test fields.
    L = zeros(2*size(W,1),size(C,3));
    for first = 1:12000:size(P,1)
        idx = first:min(first+11999,size(P,1));
        if isempty(n)
            q = body_force(P(idx,:),ex,C);
        else
            q = traction(P(idx,:),n(idx,:),ex,C);
        end
        L(1:2:end,:) = L(1:2:end,:)+W(:,idx)*q(1:2:end,:);
        L(2:2:end,:) = L(2:2:end,:)+W(:,idx)*q(2:2:end,:);
    end
end

function [z,w] = gauss01()
    % Three-point Gauss-Legendre on [0,1], exact through degree five.
    z = (1+[-sqrt(3/5) 0 sqrt(3/5)])/2;
    w = [5 8 5]/18;
end

function [phi,D,weights] = reference_rule(nv,z,w)
    % Tensor rule on the square. For a triangle use (x,y)=(r,(1-r)*s).
    % The factor (1-r) is included only in the triangular quadrature weight.
    nq = numel(z)^2;
    phi = zeros(nq,nv);
    D = zeros(2,nv,nq);
    weights = zeros(nq,1);
    g = 0;
    for i = 1:numel(z)
        for j = 1:numel(z)
            g = g+1;
            r = z(i); s = z(j);
            weights(g) = w(i)*w(j);
            if nv==3
                phi(g,:) = [(1-r)*(1-s) r (1-r)*s];
                D(:,:,g) = [-1 1 0; -1 0 1];
                weights(g) = weights(g)*(1-r);
            else
                phi(g,:) = [(1-r)*(1-s) r*(1-s) r*s (1-r)*s];
                D(:,:,g) = [-(1-s) 1-s s -s; -(1-r) -r r 1-r];
            end
        end
    end
end

function G = build_mesh(name,target,mode)
    switch name
        case 'Diagonal'
            [P,T] = diagonal_grid(target,mode);
        case 'Cartesian'
            [P,T] = cartesian_grid(target,mode);
        case 'Hexagonal'
            [P,T] = hexagonal_grid(target,mode);
        case 'Circular'
            [P,T] = circular_grid(target,mode);
        otherwise
            error('Unknown mesh family.');
    end
    N = size(P,1);
    if strcmp(mode,'uniform')
        assert(N>=target,'Uniform mesh has fewer vertices than requested.');
    end
    if strcmp(mode,'exact')
        assert(N==target,'The mesh does not have the requested number of vertices.');
    end
    [E,B,areas,h,edgeLengths] = check_geometry(P,T);
    boundary = unique(B(:));
    G.shapeName = name;
    G.Nrequested = target;
    G.N = N;
    G.P = P;
    G.T = T;
    G.E = E;
    G.B = B;
    G.cellAreas = areas;
    G.edgeLengths = edgeLengths;
    G.h = h;
    G.D = find(P(:,2)==0);
    G.J = setdiff(boundary,G.D);
    G.interior = setdiff((1:N)',boundary);
    G.interiorDofs = dofs(G.interior);
    G.fixed = dofs(G.D);
    G.free = setdiff((1:2*N)',G.fixed);
    assert(~isempty(G.interior) && numel(G.D)>=2 && ~isempty(G.J) && ...
        all(all(P(G.interior,:)>0 & P(G.interior,:)<1)), ...
        'Invalid boundary partition.');
end

function [P,T] = diagonal_grid(N,mode)
    if strcmp(mode,'uniform')
        q = max(7,ceil((sqrt(2*N-1)-1)/2));
        r = q;
        [P,T] = diamond_lattice(q,r);
        return;
    end
    % Staggered diamond lattice closed by triangular half-cells.
    if strcmp(mode,'original')
        q = max(7,round((sqrt(2*N-1)-1)/2));
        if N>100, q = max(8,q); else, q = 7; end
        r = q;
    else
        % A complete q by r lattice has 2*q*r+q+r+1 vertices.
        q = floor((sqrt(2*N-1)-1)/2);
        r = floor((N-q-1)/(2*q+1));
    end
    nx = 2*q; ny = 2*r;
    [x,y] = ndgrid(0:nx,0:ny);
    keep = mod(x+y,2)==0;
    P = [x(keep)/nx y(keep)/ny];
    ids = zeros(nx+1,ny+1);
    ids(keep) = 1:size(P,1);
    [i,j] = find(~keep);
    T = cell(numel(i),1);
    for k = 1:numel(i)
        v = [i(k)+1 j(k);i(k) j(k)+1;i(k)-1 j(k);i(k) j(k)-1];
        v = v(v(:,1)>=1 & v(:,1)<=nx+1 & v(:,2)>=1 & v(:,2)<=ny+1,:);
        c = ids(sub2ind(size(ids),v(:,1),v(:,2)));
        T{k} = c(:)';
    end
    if strcmp(mode,'exact') && size(P,1)<N
        % Add boundary midpoints, splitting only the associated half-cells.
        tri = find(cellfun(@numel,T)==3);
        edges = zeros(numel(tri),2);
        apex = zeros(numel(tri),1);
        for k = 1:numel(tri)
            v = T{tri(k)};
            X = P(v,:);
            next = [2 3 1];
            p = find(any(X==X(next,:) & (X==0 | X==1),2));
            assert(numel(p)==1,'Invalid boundary half-cell.');
            edges(k,:) = v([p next(p)]);
            apex(k) = v(next(next(p)));
        end
        pick = spread_edges(P,edges,N-size(P,1));
        for k = pick(:)'
            ab = edges(k,:);
            P(end+1,:) = mean(P(ab,:),1); %#ok<AGROW>
            mid = size(P,1);
            T{tri(k)} = [ab(1) mid apex(k)];
            T{end+1,1} = [mid ab(2) apex(k)]; %#ok<AGROW>
        end
    end
end

function [P,T] = diamond_lattice(q,r)
    % Identical diamond cells, with the unavoidable triangular boundary halves.
    nx = 2*q; ny = 2*r;
    [x,y] = ndgrid(0:nx,0:ny);
    keep = mod(x+y,2)==0;
    P = [x(keep)/nx y(keep)/ny];
    ids = zeros(nx+1,ny+1);
    ids(keep) = 1:size(P,1);
    [i,j] = find(~keep);
    T = cell(numel(i),1);
    for k = 1:numel(i)
        v = [i(k)+1 j(k);i(k) j(k)+1;i(k)-1 j(k);i(k) j(k)-1];
        v = v(v(:,1)>=1 & v(:,1)<=nx+1 & v(:,2)>=1 & v(:,2)<=ny+1,:);
        T{k} = ids(sub2ind(size(ids),v(:,1),v(:,2)))';
    end
end

function [P,T] = cartesian_grid(N,mode)
    if strcmp(mode,'uniform')
        nx = max(10,ceil(sqrt(N)));
        ny = nx;
    elseif strcmp(mode,'original')
    % Preserve the Cartesian quadrilateral cell structure: no artificial
    % Delaunay diagonals are inserted in the complete rectangular grid.
        nx = max(10,round(sqrt(N)));
        if N>100, nx = max(11,nx); end
        ny = nx;
    else
        nx = floor(sqrt(N));
        ny = floor(N/nx);
    end
    [x,y] = ndgrid(0:nx-1,0:ny-1);
    P = [x(:)/(nx-1) y(:)/(ny-1)];
    ids = reshape(1:size(P,1),nx,ny);
    T = cell((nx-1)*(ny-1),1);
    k = 0;
    for j = 1:ny-1
        for i = 1:nx-1
            k = k+1;
            T{k} = [ids(i,j) ids(i+1,j) ids(i+1,j+1) ids(i,j+1)];
        end
    end
    if strcmp(mode,'exact') && size(P,1)<N
        % One boundary midpoint per selected cell. Split that quadrilateral
        % into a quadrilateral and a triangle, with no hanging edges.
        edgeList = zeros(0,2); cellList = zeros(0,1);
        for k = 1:numel(T)
            v = T{k};
            for e = 1:4
                ab = v([e mod(e,4)+1]);
                X = P(ab,:);
                if any(all(X==0,1) | all(X==1,1))
                    edgeList(end+1,:) = ab; %#ok<AGROW>
                    cellList(end+1,1) = k; %#ok<AGROW>
                end
            end
        end
        extra = N-size(P,1);
        selected = spread_edges(P,edgeList,extra);
        % Prefer distinct cells to prevent incompatible repeated splitting.
        if numel(unique(cellList(selected)))<extra
            order = [selected(:);setdiff((1:numel(cellList))',selected(:),'stable')];
            chosen = zeros(0,1); used = false(numel(T),1);
            for h = 1:numel(order)
                e = order(h);
                if ~used(cellList(e))
                    chosen(end+1,1) = e; %#ok<AGROW>
                    used(cellList(e)) = true;
                    if numel(chosen)==extra, break; end
                end
            end
            assert(numel(chosen)==extra,'Insufficient boundary cells.');
            selected = chosen;
        end
        for h = 1:numel(selected)
            e = selected(h); k = cellList(e);
            v = T{k};
            ab = edgeList(e,:);
            t = find(v==ab(1));
            assert(v(mod(t,4)+1)==ab(2),'Invalid boundary edge orientation.');
            v = v([t:4 1:t-1]);
            P(end+1,:) = (P(v(1),:)+P(v(2),:))/2; %#ok<AGROW>
            mid = size(P,1);
            T{k} = [mid v(2) v(3)];
            T{end+1,1} = [v(1) mid v(3) v(4)]; %#ok<AGROW>
        end
    end
end

function [P,T] = hexagonal_grid(N,mode)
    if strcmp(mode,'uniform')
        q = 9;
        while true
            r = 2*round(q/sqrt(3));
            count = (r+1)*(q+1)+ceil(r/2);
            if count>=N, break; end
            q = q+1;
        end
    elseif strcmp(mode,'original')
        % Staggered triangular lattice with complete rows.
        q = max(9,round(sqrt(N*sqrt(3)/2)));
        if N>100, q = max(10,q); end
        r = 2*round(q/sqrt(3));
    else
        q = round(sqrt(N*sqrt(3)/2)-1.25);
        r = floor((N-(q+1))/(q+1.5));
        if (r+1)*(q+1)+ceil(r/2)>N, r = r-1; end
    end
    P = zeros(0,2);
    for j = 0:r
        x = ((0:q)+mod(j,2)/2)/q;
        x = unique([0 x(x>0 & x<1) 1]);
        P = [P; x(:) repmat(j/r,numel(x),1)]; %#ok<AGROW>
    end
    if strcmp(mode,'exact'), P = complete_boundary(P,N); end
    T = triangles(P);
end

function P = complete_boundary(P,N)
    % Complete a partial vertex count without moving the interior lattice.
    extra = N-size(P,1);
    if extra==0, return; end
    ids = find(any(P==0 | P==1,2));
    [~,order] = sort(atan2(P(ids,2)-0.5,P(ids,1)-0.5));
    ids = ids(order);
    edges = [ids ids([2:end 1])];
    len = sqrt(sum((P(edges(:,1),:)-P(edges(:,2),:)).^2,2));
    edges = edges(len>=0.70*max(len),:);
    pick = spread_edges(P,edges,extra);
    P = [P; (P(edges(pick,1),:)+P(edges(pick,2),:))/2];
end

function pick = spread_edges(P,edges,count)
    assert(count>0 && count<=size(edges,1),'Unexpected boundary vertex count.');
    mid = (P(edges(:,1),:)+P(edges(:,2),:))/2;
    [~,ord] = sort(atan2(mid(:,2)-0.5,mid(:,1)-0.5));
    pick = ord(1+floor(((1:count)-0.5)*numel(ord)/count));
end

function T = triangles(P)
    if exist('OCTAVE_VERSION','builtin')
        C = delaunay(P(:,1),P(:,2));
    else
        DT = delaunayTriangulation(P);
        C = DT.ConnectivityList;
    end
    a = P(C(:,2),:)-P(C(:,1),:);
    b = P(C(:,3),:)-P(C(:,1),:);
    d = a(:,1).*b(:,2)-a(:,2).*b(:,1);
    assert(all(abs(d)>0),'Degenerate triangle.');
    C(d<0,[2 3]) = C(d<0,[3 2]);
    T = num2cell(C,2);
end

function [P,T] = circular_grid(N,mode)
    if strcmp(mode,'uniform')
        q = max(10,2*ceil((sqrt(N)-1)/2));
        nx = q+1; ny = nx;
    elseif strcmp(mode,'original')
        q = max(10,2*round((sqrt(N)-1)/2));
        if N>100, q = max(12,q); end
        nx = q+1; ny = nx;
    else
        nx = floor(sqrt(N));
        ny = floor(N/nx);
    end
    [u,v] = ndgrid(linspace(-1,1,nx),linspace(-1,1,ny));
    u = u(:); v = v(:);
    r = max(abs(u),abs(v));
    d = hypot(u,v);
    factor = 1-0.65*(1-r.^2).*(1-r./max(d,eps));
    P = 0.5+0.5*bsxfun(@times,[u v],factor);
    P(abs(P)<1e-14) = 0; P(abs(P-1)<1e-14) = 1;
    ids = reshape(1:size(P,1),nx,ny);
    cells = reshape(1:(nx-1)*(ny-1),ny-1,nx-1)';
    T = cell(numel(cells),1);
    for i = 1:nx-1
        for j = 1:ny-1
            T{cells(i,j)} = [ids(i,j) ids(i+1,j) ids(i+1,j+1) ids(i,j+1)];
        end
    end
    if strcmp(mode,'uniform') || strcmp(mode,'original') || size(P,1)==N, return; end

    % All cells stay quadrilateral. In a disjoint two-by-two patch, replace
    % its center by two points and its four cells by five. The outer eight
    % patch vertices (including any on the boundary) are unchanged.
    extra = N-size(P,1);
    [ii,jj] = ndgrid(1:2:nx-2,1:2:ny-2);
    np = numel(ii);
    assert(extra<=np,'Too few patches to complete the circular mesh.');
    candidates = 1+floor(((1:extra)-0.5)*np/extra);
    candidates = [candidates setdiff(1:np,candidates)];
    for k = candidates
        i = ii(k); j = jj(k);
        block = ids(i:i+2,j:j+2);
        a = block(1,2); b = block(2,2); c = block(3,2);
        d = block(3,3); e = block(2,3); f = block(1,3);
        center = (P(a,:)+P(c,:))/2;
        old = P(b,:);
        P(b,:) = 0.60*center+0.40*P(block(2,1),:);
        P(end+1,:) = 0.60*center+0.40*P(e,:); %#ok<AGROW>
        z = size(P,1);
        new = [a b c z; c d e z; a z e f];
        patch = [new;T{cells(i,j)};T{cells(i+1,j)}];
        if ~convex_patch(P,patch)
            P(b,:) = old;
            P(end,:) = [];
            continue
        end
        T{cells(i,j+1)} = new(1,:);
        T{cells(i+1,j+1)} = new(2,:);
        T{end+1,1} = new(3,:); %#ok<AGROW>
        if size(P,1)==N, break; end
    end
end

function ok = convex_patch(P,patch)
    next = [2 3 4 1];
    x = reshape(P(patch(:),1),size(patch));
    y = reshape(P(patch(:),2),size(patch));
    dx = x(:,next)-x;
    dy = y(:,next)-y;
    turns = dx.*dy(:,next)-dy.*dx(:,next);
    ok = all(turns(:)>0);
end

function [E,B,cellAreas,h,edgeLengths] = check_geometry(P,T)
    N = size(P, 1);
    assert(size(unique(P, 'rows'), 1) == N, ...
        'The mesh must have distinct vertices.');

    % Each row vector in T lists the vertices of one cell counterclockwise.
    % Close each loop by linking its last vertex back to its first vertex.
    sides = cellfun(@numel, T);
    assert(all(sides == 3 | sides == 4), 'Expected triangles or quadrilaterals.');
    first = cumsum([1; sides(1:end - 1)]);
    last = first + sides - 1;
    vertex = [T{:}]';
    next = (2:numel(vertex) + 1)';
    next(last) = first;
    cellId = zeros(numel(vertex), 1);
    cellId(first) = 1;
    cellId = cumsum(cellId);

    % E contains only edges explicitly belonging to polygon cells.
    % A boundary edge belongs to one cell.
    % Two cells must follow their shared edge in opposite directions.
    edges = [vertex, vertex(next)];
    [E, ~, edgeId] = unique(sort(edges, 2), 'rows');
    count = accumarray(edgeId, 1);
    balance = accumarray(edgeId, sign(edges(:, 2) - edges(:, 1)));
    assert(all(count <= 2 & abs(balance) == 2 - count), ...
        'The cells do not share edges correctly.');
    B = E(count == 1, :);
    assert(N - size(E, 1) + numel(T) == 1, 'The mesh fails the Euler check.');

    % Check edge lengths and vertex connectivity.
    edgeLengths = sqrt(sum((P(E(:, 1), :) - P(E(:, 2), :)).^2, 2));
    shortest = accumarray(E(:), [edgeLengths; edgeLengths], [N, 1], @min);
    assert(all(shortest > 0), 'The mesh has an isolated vertex or an edge of zero length.');

    % Reject intersections, overlapping edges, and vertices on open edges.
    % These defects can survive the combinatorial Euler/area checks.
    validate_embedded_edges(P,E);

    X = P(vertex, :);
    direction = X(next, :) - X;
    turn = direction(:,1).*direction(next,2) - direction(:,2).*direction(next,1);
    assert(all(turn > 0), 'Cells must be strictly convex and counterclockwise.');
    assert(all(P(:) >= 0 & P(:) <= 1), 'Vertices outside the unit square.');

    boundary = unique(B(:));
    assert(isequal(boundary, find(any(P == 0 | P == 1, 2))), ...
        'The boundary vertices must lie on the sides of the square.');
    startPoint = P(B(:, 1), :);
    endPoint = P(B(:, 2), :);
    sameSide = (startPoint == endPoint) & (startPoint == 0 | startPoint == 1);
    degree = accumarray(B(:), 1, [N, 1]);
    assert(all(any(sameSide, 2)) && all(degree(boundary) == 2), ...
        'The boundary edges must form a closed square.');

    % Use the shoelace formula. Give each vertex an equal share of its cell area.
    crossTerm = X(:, 1) .* direction(:, 2) - X(:, 2) .* direction(:, 1);
    cellAreas = accumarray(cellId, crossTerm) / 2;
    share = cellAreas ./ sides;
    geoV = accumarray(vertex, share(cellId), [N, 1]);
    assert(all(cellAreas > 0) && all(geoV > 0) && abs(sum(geoV) - 1) < 1e-10, ...
        'All cell areas must be positive and add up to one.');

    % h is the largest distance between two vertices of the same cell.
    h = 0;
    other = (1:numel(vertex))';
    for step = 1:floor(max(sides) / 2)
        other = next(other);
        distance = sqrt(sum((X - X(other, :)).^2, 2));
        h = max(h, max(distance));
    end

    % The diameter is at most two edge lengths for the cells used here.
    assert(abs(sum(edgeLengths(count==1))-4)<1e-10,'Invalid perimeter.');
    assert(h <= floor(max(sides)/2) * max(edgeLengths) + 1e-12, ...
        'The cell diameter exceeds the edge bound.');
end


function validate_embedded_edges(P,E)
    % Spatial bins avoid a quadratic scan on the 50,000-vertex meshes.
    % Each padded edge box meets at most two bins along either axis.
    tol = 1e-11;
    a=P(E(:,1),:); b=P(E(:,2),:);
    lo=min(a,b)-tol; hi=max(a,b)+tol;
    n=size(E,1);
    step=max(max(hi-lo))*(1+1e-10);
    l=floor(lo/step); h=floor(hi/step);
    assert(all(all(h-l<=1)),'Invalid geometry bins.');
    w=max(h(:,1))-min(l(:,1))+1;
    bins=[l(:,1)+w*l(:,2), l(:,1)+w*h(:,2), ...
          h(:,1)+w*l(:,2), h(:,1)+w*h(:,2)];
    [~,~,key]=unique(bins(:));
    B=spones(sparse(key,repmat((1:n)',4,1),ones(4*n,1)));
    % All vertices are incident to edges. A hanging vertex therefore
    % appears as an endpoint of at least one of the candidate edges.
    for block=1:4096:n
        last=min(n,block+4095);
        [i,j]=find(B'*B(:,block:last));
        j=j+block-1;
        take=i<j & all(lo(i,:)<=hi(j,:) & lo(j,:)<=hi(i,:),2);
        i=i(take); j=j(take);
        if isempty(i), continue; end
        A=a(i,:); C=a(j,:); D=b(j,:); H=b(i,:);
        ab=H-A; cd=D-C;
        p=cross_rows(ab,C-A); q=cross_rows(ab,D-A);
        r=cross_rows(cd,A-C); s=cross_rows(cd,H-C);
        hit=((p>tol & q< -tol) | (p< -tol & q>tol)) & ...
            ((r>tol & s< -tol) | (r< -tol & s>tol));
        assert(~any(hit),'Two mesh edges cross.');
        on = open_segment(ab,C-A,p,tol) | open_segment(ab,D-A,q,tol) | ...
             open_segment(cd,A-C,r,tol) | open_segment(cd,H-C,s,tol);
        assert(~any(on),'Hanging vertex or overlapping mesh edges.');
    end
end

function z = cross_rows(a,b)
    z = a(:,1).*b(:,2)-a(:,2).*b(:,1);
end

function inside = open_segment(d,v,c,tol)
    len2 = sum(d.*d,2);
    t = sum(v.*d,2)./len2;
    inside = abs(c)<=tol*sqrt(len2) & t>tol & t<1-tol;
end

function verify_fem(families)
    % Independent patch test and virtual work balance, including degree five.
    % v1=(y,0), v2=(0,y) and u=(x*y^4,x^3*y^2).
    % int sigma_xy(u) = 5/6 and int sigma_yy(u) = 19/20 on the unit square.
    ex = [0 1;1 4;3 2];
    C = zeros(3,2,3);
    C(1,1,1) = 1;
    C(1,2,2) = 1;
    C(2,1,3) = 1;
    C(3,2,3) = 1;
    for k = 1:numel(families)
        for j = 1:5
            modes = {'exact','exact','original','uniform','uniform'};
            targets = [100 157 100 100 157];
            mode = modes{j};
            G = build_mesh(families{k},targets(j),mode);
            [U,K,b] = solve_fem(G,ex,C);
            Y = G.P(:,2);
            V = [interleave(Y,0*Y) interleave(0*Y,Y)];
            assert(norm(U(:,1:2)-V,inf)<1e-9,'Affine FE patch test failed.');
            assert(norm(V'*b(:,3)-[5/6;19/20],inf)<1e-10, ...
                'The polynomial load does not satisfy the virtual work test.');
            assert(norm(K-K',1)<1e-10 && all(all(U(G.fixed,:)==0)), ...
                'FE symmetry or fixed displacement check failed.');
            % The two numerical formulations share the same strain convention.
            op = vertex_operator(G);
            w = [ones(G.N,1)/G.N;3*ones(numel(G.J),1)/numel(G.J)];
            f = body_force(G.P,ex,C(:,:,3));
            t = traction(G.P,boundary_normals(G),ex,C(:,:,3));
            v = displacement(G.P,ex,C(:,:,3));
            M = equilibrium(op,G,v,f,t);
            S = sparse(op.row,op.col,op.val.*w(op.owner),2*G.N,2*G.N);
            g = zeros(G.N,1);
            g(G.J) = w(G.N+1:end);
            b0 = f/G.N+t.*kron(g,ones(2,1));
            assert(norm(M*w-(S(G.free,:)*v-b0(G.free)),inf)<1e-10, ...
                'Vertex model assembly check failed.');
            G.exact = V;
            [a,b] = errors_on_interior(G,V);
            assert(all([a;b]==0),'The exact solution must have zero error.');
        end
    end
end

function S = summary_data(R)
    n = numel(R.mesh);
    S.families = cell(n,1);
    S.meshHeaders = {'TargetN','N','Interior','Dirichlet','NeumannFree', ...
        'Edges','Triangles','Quads','hMax','AreaMin','AreaMax'};
    S.errorHeaders = {'TargetN','N','m30_0pct','m30_5pct','m30_10pct', ...
        'm50_0pct','m50_5pct','m50_10pct','FEM'};
    S.properties = zeros(n,numel(S.meshHeaders));
    S.MAE = zeros(n,numel(S.errorHeaders));
    S.MREpercent = S.MAE;
    S.singleTestMAE = S.MAE;
    S.singleTestMREpercent = S.MAE;
    for k = 1:size(R.mesh,1)
        for level = 1:2
            j = 2*(k-1)+level;
            G = R.mesh{k,level};
            sides = cellfun(@numel,G.T);
            S.families{j} = G.shapeName;
            S.properties(j,:) = [G.Nrequested G.N numel(G.interior) numel(G.D) ...
                numel(G.J) size(G.E,1) nnz(sides==3) nnz(sides==4) ...
                G.h min(G.cellAreas) max(G.cellAreas)];
            S.MAE(j,:) = [G.Nrequested G.N reshape(G.MAE',1,[]) G.FEM.MAE];
            S.MREpercent(j,:) = [G.Nrequested G.N reshape(G.MREpercent',1,[]) ...
                G.FEM.MREpercent];
            t = R.testIndex;
            S.singleTestMAE(j,:) = [G.Nrequested G.N ...
                reshape(squeeze(G.testMAE(t,:,:,1))',1,[]) G.FEM.testMAE(t)];
            S.singleTestMREpercent(j,:) = [G.Nrequested G.N ...
                reshape(squeeze(G.testRelativePercent(t,:,:,1))',1,[]) ...
                G.FEM.testRelativePercent(t)];
        end
    end
    assert(all(isfinite(S.singleTestMAE(:))) && ...
        all(isfinite(S.singleTestMREpercent(:))), 'Invalid selected-test table.');
    assert(all(isfinite(S.MAE(:))) && all(isfinite(S.MREpercent(:))), ...
        'Invalid error table.');
end

function write_tables(S,root)
    % Preserve all five original CSV tables in the appendix directory.
    one_table(root,'mesh_properties.csv','Mesh properties',S.families, ...
        S.meshHeaders,S.properties,8);
    one_table(root,'mean_absolute_error.csv','Mean absolute displacement error', ...
        S.families,S.errorHeaders,S.MAE,2);
    one_table(root,'mean_relative_error_percent.csv', ...
        'Mean relative L2 displacement error (%)',S.families,S.errorHeaders,S.MREpercent,2);
    one_table(root,'selected_test_mean_absolute_error.csv', ...
        'Selected test: mean absolute displacement error', ...
        S.families,S.errorHeaders,S.singleTestMAE,2);
    one_table(root,'selected_test_relative_error_percent.csv', ...
        'Selected test: relative L2 displacement error (%)', ...
        S.families,S.errorHeaders,S.singleTestMREpercent,2);
end

function write_pointwise_tables(R,root)
    % Export one row per ORIGINAL INTERIOR VERTEX and numerical method.
    % These values are not averaged over vertices or test experiments.
    absoluteFile = fullfile(root,'selected_test_pointwise_absolute_error.csv');
    relativeFile = fullfile(root,'selected_test_pointwise_relative_error_percent.csv');
    fa = fopen(absoluteFile,'wt');
    assert(fa>=0,'Cannot write pointwise absolute errors.');
    ca = onCleanup(@() fclose(fa)); %#ok<NASGU>
    fr = fopen(relativeFile,'wt');
    assert(fr>=0,'Cannot write pointwise relative errors.');
    cr = onCleanup(@() fclose(fr)); %#ok<NASGU>
    header = 'Family,TargetN,N,TestIndex,VertexID,X,Y,FEM,Proposed_m30,Proposed_m50\n';
    fprintf(fa,header);
    fprintf(fr,header);
    for k = 1:size(R.mesh,1)
        for level = 1:2
            G = R.mesh{k,level};
            t = R.testIndex;
            v = G.interior(:);
            rx = G.exact(2*v-1,t);
            ry = G.exact(2*v,t);
            normRef = hypot(rx,ry);
            % Zero analytical displacement makes the pointwise ratio undefined.
            threshold = 100*eps(max(max(normRef),1));
            U = [G.FEM.U(:,t), G.proposedU(:,t,1), G.proposedU(:,t,2)];
            dx = bsxfun(@minus,U(2*v-1,:),rx);
            dy = bsxfun(@minus,U(2*v,:),ry);
            absolute = hypot(dx,dy);
            relative = nan(size(absolute));
            valid = normRef>threshold;
            relative(valid,:) = 100*bsxfun(@rdivide,absolute(valid,:),normRef(valid));
            for j = 1:numel(v)
                prefix = sprintf('%s,%d,%d,%d,%d,%.16g,%.16g', ...
                    G.shapeName,G.Nrequested,G.N,t,v(j),G.P(v(j),1),G.P(v(j),2));
                fprintf(fa,'%s,%.16g,%.16g,%.16g\n',prefix,absolute(j,:));
                fprintf(fr,'%s,%.16g,%.16g,%.16g\n',prefix,relative(j,:));
            end
        end
    end
end

function one_table(root,name,heading,families,headers,values,nInteger) %#ok<INUSD>
    % Archive the full comparison silently. The paper summary is printed once.
    [fid,guard] = csv_open(fullfile(root,name),['Family,' strjoin(headers,',')]); %#ok<NASGU>
    for j=1:size(values,1)
        csv_values(fid,families{j},values(j,:));
    end
end

function C = field_correlations(G,U)
    % One row per load. Only original, strictly interior vertices are used.
    v = G.interior(:);
    C = component_correlations(G.exact(2*v-1,:),G.exact(2*v,:), ...
                               U(2*v-1,:),U(2*v,:));
end

function C = component_correlations(x,y,u,v)
    % The two signed components have equal weight. Magnitude is separate.
    cx = pearson_columns(x,u);
    cy = pearson_columns(y,v);
    cm = pearson_columns(hypot(x,y),hypot(u,v));
    C = [cx cy (cx+cy)/2 cm];
end

function rho = pearson_columns(a,b)
    % Pair the same vertices. A constant component has no correlation.
    assert(isequal(size(a),size(b)) && all(isfinite(a(:))) && all(isfinite(b(:))), ...
        'Correlation inputs must have equal size and finite entries.');
    rho = nan(size(a,2),1);
    if size(a,1)<2, return; end
    % Rescaling before centering prevents overflow and preserves the sign.
    sa = max(abs(a),[],1); sb = max(abs(b),[],1);
    sa(sa==0) = 1; sb(sb==0) = 1;
    a = bsxfun(@rdivide,a,sa); b = bsxfun(@rdivide,b,sb);
    a = bsxfun(@minus,a,mean(a,1)); b = bsxfun(@minus,b,mean(b,1));
    na = sqrt(sum(a.^2,1)); nb = sqrt(sum(b.^2,1));
    tol = 100*eps*sqrt(size(a,1));
    ok = na>tol & nb>tol;
    if any(ok)
        x = bsxfun(@rdivide,a(:,ok),na(ok));
        y = bsxfun(@rdivide,b(:,ok),nb(ok));
        % The squared distance is accurate for correlations close to one.
        r = 1-0.5*sum((x-y).^2,1);
        rho(ok) = max(-1,min(1,r(:)));
    end
end

function G = restore_correlations(G,F)
    % Upgrade a saved run made before the correlation outputs were added.
    % Reuse the saved weights for any noisy fields not stored in results.mat.
    if isfield(G,'testCorrelation') && isfield(G.FEM,'testCorrelation'), return; end
    assert(isfield(G,'weights') && isfield(G,'proposedU') && isfield(G.FEM,'U'), ...
        'This saved run is incomplete. Run the experiment again.');
    G.FEM.testCorrelation = field_correlations(G,G.FEM.U);
    G.testCorrelation = nan(numel(G.test),4,numel(G.sizes),numel(G.noise),max(G.repeats));
    op = vertex_operator(G);
    terms = F.coeff(:,:,G.test);
    f = body_force(G.P,F.ex,terms);
    t = traction(G.P,boundary_normals(G),F.ex,terms);
    for i=1:numel(G.sizes)
        for p=1:numel(G.noise)
            for k=1:G.repeats(p)
                if G.noise(p)==0
                    U = G.proposedU(:,:,i);
                else
                    U = solve_discrete(op,G,G.weights(:,i,p,k),f,t);
                end
                G.testCorrelation(:,:,i,p,k) = field_correlations(G,U);
            end
        end
    end
end

function D = metrics_by_load(G,i,p)
    % Columns are a_s, r_s, rho_x, rho_y, rho, rho_magnitude.
    % The third dimension indexes independent noise realizations.
    if i==0
        D = [G.FEM.testMAE G.FEM.testRelativePercent G.FEM.testCorrelation];
        return
    end
    D = nan(numel(G.test),6,G.repeats(p));
    for k=1:G.repeats(p)
        D(:,:,k) = [G.testMAE(:,i,p,k) G.testRelativePercent(:,i,p,k) ...
                    G.testCorrelation(:,:,i,p,k)];
    end
end

function S = descriptive_stats(X)
    % Statistics over test loads after averaging repeated fits for each load.
    % Missing component correlations remain undefined for that load.
    S = nan(size(X,2),7);
    for j=1:size(X,2)
        x = X(:,j);
        x = x(isfinite(x));
        S(j,1) = numel(x);
        if ~isempty(x)
            S(j,[2 4 5 6]) = [mean(x) median(x) min(x) max(x)];
        end
        if numel(x)>1
            S(j,3) = std(x,0);
            S(j,7) = var(x,0);
        end
    end
end

function [profile,samples] = selected_profile(G,F,t)
    % The same 121 points and interpolation rule as the Figure 5 profiles.
    x = linspace(0,1,121)';
    y = 0.5*ones(size(x));
    W = display_interpolant(G,x',0.5);
    A = displacement([x y],F.ex,F.coeff(:,:,G.test(t)));
    V = [G.proposedU(:,t,1) G.proposedU(:,t,2) G.FEM.U(:,t)];
    ux = W*V(1:2:end,:); uy = W*V(2:2:end,:);
    ax = A(1:2:end); ay = A(2:2:end);
    samples = [x y ax ay ux(:,1) uy(:,1) ux(:,2) uy(:,2) ux(:,3) uy(:,3)];
    profile = component_correlations(repmat(ax,1,3),repmat(ay,1,3),ux,uy);
end

function [fid,guard] = csv_open(file,header)
    fid = fopen(file,'wt');
    assert(fid>=0,'Unable to open %s for writing.',file);
    guard = onCleanup(@() fclose(fid));
    fprintf(fid,'%s\n',header);
end

function csv_values(fid,prefix,x)
    fprintf(fid,'%s',prefix);
    fprintf(fid,',%.17g',x);
    fprintf(fid,'\n');
end

function main = write_statistics(R,root,extra)
    % Keep the command window short. Full data go to the appendix files.
    keys = 'Family,TargetN,N,Method,TrainingSize,NoisePct';
    names = {'MAE','RelativeL2Pct','PearsonX','PearsonY','MeanXY','PearsonMagnitude'};
    measures = strjoin(names,',');
    mainHeader = [keys ',ValidTests,MAE,MeanRelativeL2Pct,MeanRho,SDRho,' ...
        'TestIndex,PolynomialID,TestMAE,TestRelativeL2Pct,TestRho'];
    [fm,c1] = csv_open(fullfile(root,'main_results.csv'),mainHeader); %#ok<NASGU>
    [fr,c2] = csv_open(fullfile(extra,'test_metrics.csv'), ...
        [keys ',Repeat,TestIndex,PolynomialID,' measures]); %#ok<NASGU>
    [fl,c3] = csv_open(fullfile(extra,'test_means.csv'), ...
        [keys ',Repeats,TestIndex,PolynomialID,' measures]); %#ok<NASGU>
    [fs,c4] = csv_open(fullfile(extra,'statistics.csv'), ...
        [keys ',Repeats,Measure,ValidTests,Mean,SampleSD,Median,Minimum,Maximum,SampleVariance']); %#ok<NASGU>
    [ft,c5] = csv_open(fullfile(extra,'selected_test.csv'), ...
        [keys ',Repeat,TestIndex,PolynomialID,' measures]); %#ok<NASGU>
    [fw,c6] = csv_open(fullfile(extra,'weight_deviations.csv'), ...
        [keys ',Repeats,MSE_V,MSE_A,MRD_V_Pct,MRD_A_Pct']); %#ok<NASGU>
    [fp,c7] = csv_open(fullfile(extra,'selected_profile.csv'), ...
        [keys ',TestIndex,PolynomialID,Points,PearsonX,PearsonY,MeanXY,PearsonMagnitude']); %#ok<NASGU>
    [fx,c8] = csv_open(fullfile(extra,'profile_samples.csv'), ...
        ['Family,TargetN,N,TestIndex,PolynomialID,x,y,ExactX,ExactY,' ...
         'Proposed30X,Proposed30Y,Proposed50X,Proposed50Y,FEMX,FEMY']); %#ok<NASGU>
    t = R.testIndex;
    main = struct('header',mainHeader,'family',{{}},'method',{{}},'values',[]);
    row = 0;
    for k = 1:size(R.mesh,1)
        for level = 1:2
            G = R.mesh{k,level};
            base = sprintf('%s,%d,%d',G.shapeName,G.Nrequested,G.N);
            [P,Q] = selected_profile(G,R.fields,t);
            line = sprintf('%s,%d,%d',base,t,G.test(t));
            for j=1:size(Q,1), csv_values(fx,line,Q(j,:)); end
            for i = [1:numel(G.sizes) 0]
                if i==0
                    method = 'FEM'; m = 0; cols = 1;
                else
                    method = 'Proposed'; m = G.sizes(i); cols = 1:numel(G.noise);
                end
                for p = cols
                    noise = G.noise(p);
                    key = sprintf('%s,%s,%d,%d',base,method,m,noise);
                    D = metrics_by_load(G,i,p);
                    nr = size(D,3);
                    % An undefined repeat leaves this load undefined for that metric.
                    avg = mean(D,3);
                    S = descriptive_stats(avg);
                    for j = 1:numel(names)
                        csv_values(fs,sprintf('%s,%d,%s',key,nr,names{j}),S(j,:));
                    end
                    for s = 1:numel(G.test)
                        csv_values(fl,key,[nr s G.test(s) avg(s,:)]);
                        for r=1:nr
                            csv_values(fr,key,[r s G.test(s) D(s,:,r)]);
                        end
                    end
                    % Match the legacy selected-test tables at positive noise.
                    csv_values(ft,key,[1 t G.test(t) D(t,:,1)]);
                    if i>0
                        csv_values(fw,key,[nr G.MSEV(i,p) G.MSEA(i,p) ...
                            G.MAPEV(i,p) G.MAPEA(i,p)]);
                    end
                    if noise==0
                        ix=i; if i==0, ix=3; end
                        csv_values(fp,key,[t G.test(t) size(Q,1) P(ix,:)]);
                        if m==50 || i==0
                            z = [S(5,1) S(1,2) S(2,2) S(5,2) S(5,3) ...
                                 t G.test(t) avg(t,1) avg(t,2) avg(t,5)];
                            csv_values(fm,key,z);
                            row=row+1;
                            main.family{row,1} = G.shapeName;
                            main.method{row,1} = method;
                            main.values(row,:) = [G.Nrequested G.N m noise z];
                        end
                    end
                end
            end
        end
    end
end

function print_main(M,t)
    % Print one table for m=50 without noise and for FEM on the same mesh.
    fprintf('\nInterior vertices | 20 test loads | Proposed m=50, noise 0%% | FEM\n');
    fprintf('Rho = (Pearson X + Pearson Y)/2. SD is over valid test loads. Selected test %d.\n',t);
    fprintf('%-10s %7s %-9s %11s %11s %14s %11s %5s %14s\n', ...
        'Family','N','Method','MAE','MRE (%)','Mean rho','SD rho','Valid','Test rho');
    for j=1:size(M.values,1)
        x = M.values(j,:);
        fprintf('%-10s %7d %-9s %11.5g %11.5g %14.11f %11.4g %5d %14.11f\n', ...
            M.family{j},x(2),M.method{j},x(6),x(7),x(8),x(9),x(5),x(14));
    end
end

function save_review_bundle(R,root,extra)
    % Only compact outputs are needed to update the paper.
    file = fullfile(extra,'run_info.txt');
    fid = fopen(file,'wt');
    assert(fid>=0,'Cannot write the run information.');
    guard = onCleanup(@() fclose(fid));
    fprintf(fid,'Mesh mode %s. Targets %d and %d. Seed 42. Test index %d.\n', ...
        R.meshMode,R.counts(1),R.counts(2),R.testIndex);
    fprintf(fid,'Runtime %s. Test polynomial IDs in order:',version);
    fprintf(fid,' %d',R.fields.test);
    fprintf(fid,'\nTraining polynomial IDs in order:');
    fprintf(fid,' %d',R.fields.train);
    fprintf(fid,'\nFEM uses TrainingSize=0 and NoisePct=0 as labels only.\n');
    fprintf(fid,'Test metrics use strictly interior vertices. RelativeL2Pct is a ratio of field norms.\n');
    fprintf(fid,'MeanXY is the mean of the two signed Pearson correlations within a test.\n');
    fprintf(fid,'NaN indicates an undefined correlation. The mean of the repeats requires all repeats.\n');
    fprintf(fid,'Sample SD and sample variance use the valid test count minus one.\n');
    fprintf(fid,'Test means average repeats first. The selected-test CSV uses the first repeat.\n');
    fprintf(fid,'Profiles are separate. They use 121 points on y=0.5 with P1/Q1 interpolation.\n');
    clear guard
    files = {'main_results.csv'};
    names = {'mesh_properties.csv','mean_absolute_error.csv','mean_relative_error_percent.csv', ...
        'selected_test_mean_absolute_error.csv','selected_test_relative_error_percent.csv', ...
        'statistics.csv','test_means.csv','test_metrics.csv','selected_test.csv', ...
        'weight_deviations.csv','selected_profile.csv','profile_samples.csv','run_info.txt'};
    for j=1:numel(names), files{end+1}=fullfile('appendix',names{j}); end %#ok<AGROW>
    try
        archive = [tempname(root) '.zip'];
        zip(archive,files,root);
        movefile(archive,fullfile(root,'paper_update.zip'),'f');
    catch err
        warning('Could not create paper_update.zip. All CSV files are available. %s',err.message);
    end
end

function verify_correlations()
    x = (1:5)'; y = x.^2;
    C = component_correlations([x x],[y y],[3*x+4 -x],[2*y y]);
    assert(max(abs(C(1,1:3)-1))<1e-12 && abs(C(2,3))<1e-12);
    B = component_correlations(x,y,ones(size(x)),y);
    assert(isnan(B(1)) && isnan(B(3)) && abs(B(2)-1)<1e-12);
    S = descriptive_stats([1 2;3 nan;5 4]);
    assert(S(1,2)==3 && S(1,3)==2 && S(2,1)==2 && S(2,7)==2);
end

function plot_coarse_meshes(fig,R,scale)
    % Plot only edges from the original cell boundaries.
    for k=1:4
        G=R.mesh{k,1};
        ax=axes('Parent',fig,'Position',[0.025+(k-1)*0.249 0.12 0.205 0.74]);
        X=reshape(G.P(G.E(:),1),[],2);
        Y=reshape(G.P(G.E(:),2),[],2);
        sep=nan(size(X,1),1);
        plot(ax,reshape([X sep]',[],1),reshape([Y sep]',[],1), ...
            'Color',[.12 .30 .46],'LineWidth',.75*scale);
        hold(ax,'on');
        plot(ax,G.P(G.D,1),G.P(G.D,2),'r.','MarkerSize',12*scale);
        set(ax,'DataAspectRatio',[1 1 1],'XTick',[0 1],'YTick',[0 1], ...
            'XLim',[-.04 1.04],'YLim',[-.04 1.04],'Box','on','FontSize',10*scale);
        title(ax,sprintf('%s  (N = %d)',G.shapeName,G.N),'FontSize',12*scale);
    end
end

function plot_results(R,opts)
    % Figure 2 includes FEM; Figure 5 displays the selected test.
    % Figure 6 maps pointwise errors at original interior vertices.
    % Pointwise values are also exported to two CSV files.
    names = {'figure1_weights','figure2_test_error','figure3_uniform_weight_mse', ...
        'figure4_uniform_weight_mean_relative','figure5_displacements', ...
        'figure6_selected_test_errors'};
    failures = {};
    for k = 0:numel(R.families)
        if k==0
            folder = opts.outputDir;
            list = [-1 0];
        else
            folder = fullfile(opts.outputDir,lower(R.families{k}));
            if ~exist(folder,'dir'), mkdir(folder); end
            list = 1:6;
        end
        for num = list
            if num==-1
                name = 'coarse_meshes';
                titleText = 'Coarse meshes';
                wh = [1320 360];
            elseif num==0
                name = 'comparison_all_meshes';
                titleText = 'Displacement errors for all meshes';
                wh = [1350 1060];
            else
                name = names{num};
                titleText = [R.families{k} '  |  ' strrep(name,'_',' ')];
                wh = [1320 720];
                if num==5, wh = [1380 1060]; end
                if num==6, wh = [1200 1250]; end
            end
            destination = fullfile(folder,name);
            try
                local = opts;
                local.showFigures = opts.showFigures && (num==-1 || num==5);
                fig = [];
                [fig,scale] = new_window(titleText,wh,local);
                if num==-1
                    plot_coarse_meshes(fig,R,scale);
                elseif num==0
                    plot_overview(fig,R.summary,scale);
                elseif num==1
                    plot_weights(fig,R.mesh(k,:),scale);
                elseif num==5
                    plot_displacements(fig,R.mesh(k,:),R.fields,R.testIndex,scale);
                elseif num==6
                    plot_selected_test_errors(fig,R.mesh(k,:),R.testIndex,scale);
                else
                    plot_metric_pair(fig,R.mesh(k,:),num,scale);
                end
                drawnow;
                export_figure(fig,destination,opts);
                if ~local.showFigures, close(fig); end
            catch err
                failures{end+1} = destination; %#ok<AGROW>
                warning('Unable to export %s. %s',destination,err.message);
                if ~isempty(fig) && ishandle(fig), close(fig); end
            end
        end
    end
    if ~isempty(failures)
        error('Export failed for %d figure(s). Check the warnings and use replot.',numel(failures));
    end
end

function plot_selected_test_errors(fig,pair,index,scale)
    % Figure 6: three method columns and four error/resolution rows.
    % Errors use original interior vertices, without interpolation or averaging.
    methods = {'FEM','Proposed m=30','Proposed m=50'};
    absError = cell(2,3);
    relError = cell(2,3);
    absMax = 0;
    relMax = 0;
    for level = 1:2
        G = pair{level};
        vertices = G.interior(:);
        refX = G.exact(2*vertices-1,index);
        refY = G.exact(2*vertices,index);
        refNorm = hypot(refX,refY);
        threshold = 100*eps(max(max(refNorm),1));
        solutions = {G.FEM.U(:,index),G.proposedU(:,index,1), ...
            G.proposedU(:,index,2)};
        for method = 1:3
            V = solutions{method};
            absolute = hypot(V(2*vertices-1)-refX, ...
                V(2*vertices)-refY);
            relative = nan(size(absolute));
            valid = refNorm>threshold;
            relative(valid) = 100*absolute(valid)./refNorm(valid);
            absError{level,method} = absolute;
            relError{level,method} = relative;
            absMax = max(absMax,max(absolute));
            if any(valid)
                relMax = max(relMax,max(relative(valid)));
            end
        end
    end

    set(fig,'Colormap',field_colors());
    annotation(fig,'textbox',[0.045 0.947 0.91 0.038], ...
        'String',sprintf('%s mesh | Test %d | Pointwise displacement errors', ...
        pair{1}.shapeName,index),'EdgeColor','none', ...
        'FontName','Arial','FontSize',17*scale,'FontWeight','bold');
    annotation(fig,'textbox',[0.045 0.915 0.91 0.025], ...
        'String','Original interior vertices | Training noise 0% | No interpolation or averaging', ...
        'EdgeColor','none','FontSize',10*scale);

    % The method name is displayed once at the top of each column.
    xPos = [0.19 0.445 0.70];
    panelW = 0.19;
    panelH = 0.165;
    yPos = [0.724 0.532 0.340 0.148];
    for method = 1:3
        annotation(fig,'textbox',[xPos(method) 0.884 panelW 0.025], ...
            'String',methods{method},'EdgeColor','none', ...
            'HorizontalAlignment','center','FontSize',12*scale, ...
            'FontWeight','bold','Interpreter','none');
    end
    labels = {'Absolute error','Relative error (%)', ...
        'Absolute error','Relative error (%)'};
    for row = 1:4
        level = 1+floor((row-1)/2);
        isRelative = mod(row,2)==0;
        G = pair{level};
        P = G.P(G.interior,:);
        rowText = {sprintf('N = %d',G.N),labels{row}};
        for ln=1:2
            yLabel = yPos(row)+0.086-0.022*(ln-1);
            annotation(fig,'textbox',[0.008 yLabel 0.164 0.024], ...
                'String',rowText{ln},'FitBoxToText','off','EdgeColor','none', ...
                'FontSize',9.5*scale,'FontWeight','bold', ...
                'HorizontalAlignment','center','VerticalAlignment','middle');
        end
        for method = 1:3
            if isRelative
                values = relError{level,method};
                upper = max(relMax,eps);
            else
                values = absError{level,method};
                upper = max(absMax,eps);
            end
            ax = axes('Parent',fig,'Units','normalized', ...
                'Position',[xPos(method) yPos(row) panelW panelH]);
            hold(ax,'on');
            good = isfinite(values);
            if any(good)
                scatter(ax,P(good,1),P(good,2),max(7,1300/G.N), ...
                    values(good),'filled');
            end
            if any(~good)
                plot(ax,P(~good,1),P(~good,2),'x', ...
                    'Color',[0.6 0.6 0.6],'MarkerSize',4);
            end
            set(ax,'CLim',[0 upper],'XLim',[0 1],'YLim',[0 1], ...
                'DataAspectRatio',[1 1 1],'Box','on', ...
                'XTick',[0 0.5 1],'YTick',[0 0.5 1], ...
                'FontSize',8*scale);
        end
    end

    % Separate colorbars for absolute and relative errors; limits are shared
    % between resolutions for all three numerical methods.
    limits = [max(absMax,eps) max(relMax,eps)];
    barLeft = [0.19 0.57];
    barLabels = {'Absolute error (displacement units)', ...
        'Pointwise relative error (%)'};
    for group = 1:2
        barAx = axes('Parent',fig,'Units','normalized', ...
            'Position',[barLeft(group) 0.069 0.29 0.012], ...
            'Visible','off','CLim',[0 limits(group)]);
        cb = colorbar(barAx,'Location','southoutside');
        set(cb,'Units','normalized', ...
            'Position',[barLeft(group) 0.069 0.29 0.014],'FontSize',9*scale);
        if exist('OCTAVE_VERSION','builtin')
            set(cb,'XTick',linspace(0,limits(group),5));
            xlabel(cb,barLabels{group},'FontSize',10*scale);
        else
            set(cb,'Ticks',linspace(0,limits(group),5));
            cb.Label.String = barLabels{group};
            cb.Label.FontSize = 10*scale;
        end
    end
    annotation(fig,'textbox',[0.19 0.012 0.72 0.026], ...
        'String','Gray crosses indicate undefined pointwise relative errors.', ...
        'EdgeColor','none','FontSize',9*scale);
end

function [fig,scale] = new_window(name,wh,opts)
    tag = ['square_FEM_' name];
    old = findall(0,'Type','figure','Tag',tag);
    if isempty(old)
        fig = figure('Visible','off');
    else
        fig = old(1);
        clf(fig,'reset');
    end
    factor = 1;
    screen = get(0,'ScreenSize');
    if screen(3)>100 && screen(4)>150 && opts.showFigures
        factor = max(0.50,min([1 (screen(3:4)-[48 125])./wh]));
    end
    visible = 'off';
    if opts.showFigures, visible = 'on'; end
    ppi = get(0,'ScreenPixelsPerInch');
    scale = factor*96/ppi;
    set(fig,'Units','pixels','Position',[18 45 round(factor*wh)], ...
        'Name',name,'NumberTitle','off','Tag',tag,'Color','w', ...
        'DefaultAxesFontName','Arial','DefaultTextFontName','Arial', ...
        'PaperPositionMode','auto','InvertHardcopy','off','Visible',visible);
end

function export_figure(fig,base,opts)
    % Move complete files into place to avoid partially written images.
    temp = tempname(fileparts(base));
    try
        print(fig,[temp '.png'],'-dpng',sprintf('-r%d',opts.dpi));
        movefile([temp '.png'],[base '.png'],'f');
        if opts.saveFig
            savefig(fig,[temp '.fig']);
            movefile([temp '.fig'],[base '.fig'],'f');
        end
    catch err
        if exist([temp '.png'],'file'), delete([temp '.png']); end
        if exist([temp '.fig'],'file'), delete([temp '.fig']); end
        rethrow(err);
    end
end

function ax = canvas(fig,width,height)
    ax = axes('Parent',fig,'Units','normalized','Position',[0 0 1 1], ...
        'XLim',[0 width],'YLim',[0 height],'YDir','reverse', ...
        'Visible','off','NextPlot','add');
end

function label(ax,x,y,s,pt,c,align,weight)
    text(ax,x,y,s,'Interpreter','none','FontName','Arial','FontSize',pt, ...
        'FontWeight',weight,'Color',c,'HorizontalAlignment',align, ...
        'VerticalAlignment','middle','Clipping','off');
end

function rule(ax,x,y,color,width)
    line('Parent',ax,'XData',x,'YData',y,'Color',color,'LineWidth',width);
end

function plot_overview(fig,S,scale)
    ax = canvas(fig,1350,1060);
    ink = [0.05 0.16 0.25];
    muted = [0.22 0.32 0.40];
    green = [0.00 0.39 0.41];
    label(ax,44,38,'Displacement errors by mesh and method',19*scale,ink,'left','bold');
    label(ax,44,76,'20 test loads   /   Interior vertices only   /   Columns show noise in the training displacements', ...
        11.5*scale,muted,'left','normal');
    labels = {'Mean absolute error','Mean relative L2 error (%)'};
    names = {'MAE','MREpercent'};
    x0 = 285; w = 144; h = 42;
    for b = 1:2
        top = 177+(b-1)*466;
        X = S.(names{b});
        A = X(:,3:end);
        limits = shade_limits(A);
        label(ax,44,top-48,labels{b},13*scale,ink,'left','bold');
        label(ax,x0+1.5*w,top-54,'Proposed, m = 30',12*scale,green,'center','bold');
        label(ax,x0+4.5*w,top-54,'Proposed, m = 50',12*scale,green,'center','bold');
        label(ax,x0+6.5*w+12,top-38,'FEM',13*scale,ink,'center','bold');
        for j = 1:6
            pct = mod(j-1,3)*5;
            label(ax,x0+(j-0.5)*w,top-20,sprintf('%d%%',pct),11*scale,muted,'center','bold');
        end
        label(ax,44,top-15,'Family',10.5*scale,muted,'left','bold');
        label(ax,256,top-15,'Vertices',10.5*scale,muted,'right','bold');
        for i = 1:size(A,1)
            y = top+(i-1)*h+floor((i-1)/2)*5;
            label(ax,44,y+h/2,S.families{i},11*scale,ink,'left','normal');
            label(ax,256,y+h/2,sprintf('%d',X(i,2)),11*scale,ink,'right','normal');
            for j = 1:7
                x = x0+(j-1)*w+12*(j==7);
                heat_cell(ax,[x y w h],A(i,j),limits,10.8*scale);
            end
        end
        label(ax,44,top+378,shade_note(limits),10.5*scale,muted,'left','normal');
    end
end

function plot_metric_pair(fig,pair,number,scale)
    ax = canvas(fig,1320,720);
    ink = [0.05 0.16 0.25]; muted = [0.22 0.32 0.40];
    if number==2
        heading = 'Interior displacement errors';
        note = '20 test loads   /   Noise applies only to the training displacements   /   One FEM result per mesh';
        field = {'MAE','MREpercent'};
        units = {'Mean absolute error','Mean relative L2 error (%)'};
    else
        note = 'Reference weights are uniform   /   Columns show noise in the training displacements';
        units = {'Domain area weights','Neumann boundary weights'};
        if number==3
            heading = 'Mean squared deviation from uniform weights';
            field = {'MSEV','MSEA'};
        else
            heading = 'Mean absolute relative deviation from uniform weights (%)';
            field = {'MAPEV','MAPEA'};
        end
    end
    label(ax,46,42,[pair{1}.shapeName ' mesh   /   ' heading],18*scale,ink,'left','bold');
    label(ax,46,79,note,11.7*scale,muted,'left','normal');
    x0 = [130 760]; width = 514;
    for col = 1:2
        label(ax,x0(col)+width/2,129,sprintf('N = %d vertices',pair{col}.N), ...
            14.5*scale,ink,'center','bold');
    end
    rule(ax,[45 1275],[154 154],[0.76 0.81 0.84],1);
    for row = 1:2
        top = 257+265*(row-1);
        data = {pair{1}.(field{row}),pair{2}.(field{row})};
        allValues = [data{1}(:);data{2}(:)];
        if number==2
            fe = [pair{1}.FEM.(field{row}) pair{2}.FEM.(field{row})];
            allValues = [allValues;fe(:)]; %#ok<AGROW>
        end
        limits = shade_limits(allValues);
        label(ax,46,top-66,units{row},14*scale,ink,'left','bold');
        label(ax,1274,top-66,shade_note(limits),10.3*scale,muted,'right','normal');
        w = width/(3+(number==2));
        h = 75;
        for col = 1:2
            for i = 1:2
                y = top+(i-1)*h;
                label(ax,x0(col)-14,y+h/2,sprintf('m = %d',pair{col}.sizes(i)), ...
                    11*scale,ink,'right','bold');
                for j = 1:3
                    x = x0(col)+(j-1)*w;
                    if i==1
                        label(ax,x+w/2,top-21,sprintf('%d%%',pair{col}.noise(j)), ...
                            11*scale,muted,'center','bold');
                    end
                    heat_cell(ax,[x y w h],data{col}(i,j),limits,11.5*scale);
                end
            end
            if number==2
                x = x0(col)+3*w+8;
                label(ax,x+(w-8)/2,top-21,'FEM',11.8*scale,ink,'center','bold');
                heat_cell(ax,[x top w-8 2*h],fe(col),limits,11.5*scale);
            end
        end
    end
end

function limits = shade_limits(A)
    assert(all(isfinite(A(:))) && all(A(:)>=0),'Invalid values for the heat map.');
    lo = min(A(:)); hi = max(A(:));
    useLog = lo>0 && hi/lo>=20;
    if useLog, lo = log10(lo); hi = log10(hi); end
    limits = [lo hi useLog];
end

function s = shade_note(limits)
    if limits(3)
        s = 'Darker cells indicate larger values. Colors use a logarithmic scale.';
    else
        s = 'Darker cells indicate larger values. Colors use a linear scale.';
    end
end

function heat_cell(ax,rect,value,limits,fs)
    persistent colors
    if isempty(colors)
        stops = [233 246 246;158 219 212;63 171 179;30 109 145;17 48 88]/255;
        colors = interp1(0:4,stops,linspace(0,4,256)','linear');
    end
    v = value;
    if limits(3), v = log10(value); end
    ratio = (v-limits(1))/max(limits(2)-limits(1),eps);
    color = colors(1+round(255*min(1,max(0,ratio))),:);
    x = rect(1); y = rect(2); w = rect(3); h = rect(4);
    patch('Parent',ax,'XData',x+[0;w;w;0],'YData',y+[0;0;h;h], ...
        'FaceColor',color,'EdgeColor',[1 1 1],'LineWidth',1.4);
    fg = [0.03 0.11 0.18];
    if color*[0.2126;0.7152;0.0722]<0.48, fg = [1 1 1]; end
    if value>0 && (value<0.001 || value>=1e4)
        s = sprintf('%.3e',value);
    else
        s = sprintf('%.4g',value);
    end
    label(ax,x+w/2,y+h/2,s,fs,fg,'center','bold');
end

function plot_weights(fig,pair,scale)
    bg = canvas(fig,1320,720);
    ink = [0.05 0.16 0.25]; muted = [0.22 0.32 0.40];
    label(bg,37,37,[pair{1}.shapeName ' mesh   /   Recovered weights'],18*scale,ink,'left','bold');
    label(bg,37,74,'Training noise 0%   /   Red points mark the fixed bottom edge', ...
        11*scale,muted,'left','normal');
    titles = {'Mesh','Domain, m = 30','Domain, m = 50','Neumann, m = 30','Neumann, m = 50'};
    hi = [eps eps];
    for row = 1:2
        G = pair{row};
        W = G.weights(:,:,1,1);
        hi = max(hi,[max(max(W(1:G.N,:))) max(max(W(G.N+1:end,:)))]);
    end
    set(fig,'Colormap',field_colors());
    for col = 1:5
        x = 0.043+0.193*(col-1);
        label(bg,(x+0.08)*1320,117,titles{col},12*scale,ink,'center','bold');
        for row = 1:2
            G = pair{row};
            W = G.weights(:,:,1,1);
            pos = [x 0.498-0.345*(row-1) 0.160 0.293];
            ax = axes('Parent',fig,'Position',pos);
            if col==1
                a = G.P(G.E(:,1),:);
                b = G.P(G.E(:,2),:);
                gap = nan(size(a,1),1);
                xx = reshape([a(:,1) b(:,1) gap]',[],1);
                yy = reshape([a(:,2) b(:,2) gap]',[],1);
                plot(ax,xx,yy,'Color',[0.27 0.38 0.47],'LineWidth',0.70*scale);
                hold(ax,'on');
                plot(ax,G.P(G.D,1),G.P(G.D,2),'r.','MarkerSize',12*scale);
                ylabel(ax,sprintf('N = %d',G.N),'FontWeight','bold');
            else
                if col<=3
                    ids = 1:G.N; values = W(ids,col-1); group = 1;
                else
                    ids = G.J; values = W(G.N+1:end,col-3); group = 2;
                end
                sz = max(2,min(30,7100/G.N))*scale^2;
                scatter(ax,G.P(ids,1),G.P(ids,2),sz,values,'filled');
                set(ax,'CLim',[0 hi(group)]);
            end
            set(ax,'XLim',[-0.05 1.05],'YLim',[-0.05 1.05],'XTick',[0 1], ...
                'YTick',[0 1],'Box','on','FontSize',9*scale,'DataAspectRatio',[1 1 1]);
        end
    end
    for g = 1:2
        pos = [0.25+0.385*(g-1) 0.071 0.32 0.019];
        color_key(fig,pos,hi(g),false,scale);
    end
end

function c = field_colors()
    stops = [243 249 247;189 230 220;103 199 194;43 158 174;35 110 152;39 59 112]/255;
    c = interp1(0:5,stops,linspace(0,5,256)','linear');
end

function color_key(fig,pos,hi,vertical,scale,shift)
    ax = axes('Parent',fig,'Units','normalized','Position',pos);
    v = linspace(0,hi,256);
    ticks = linspace(0,hi,5);
    values = ticks;
    if nargin==6 && shift>0
        values = shift*expm1(ticks);
    end
    labels = arrayfun(@(a) sprintf('%.3g',a),values,'UniformOutput',false);
    if vertical
        imagesc(ax,[0 1],[0 hi],repmat(v',1,2),[0 hi]);
        set(ax,'YDir','normal','XTick',[],'YTick',ticks,'YTickLabel',labels, ...
            'YAxisLocation','right');
    else
        imagesc(ax,[0 hi],[0 1],repmat(v,2,1),[0 hi]);
        set(ax,'XTick',ticks,'XTickLabel',labels,'YTick',[]);
    end
    set(ax,'Box','on','TickLength',[0 0],'FontSize',9.5*scale, ...
        'XLim',[0 1]*(vertical+(~vertical)*hi), ...
        'YLim',[0 1]*((~vertical)+vertical*hi));
end

function plot_displacements(fig,pair,F,index,scale)
    % Use the continuous polynomial itself for the analytical column.
    % Nodal solutions are sampled via the actual P1/Q1 connectivity for
    % display and the separate centerline comparison. All field scores
    % use original interior values only.
    x = linspace(0,1,121);
    [X,Y] = meshgrid(x,x);
    testID = F.test(index);
    U = displacement([X(:) Y(:)],F.ex,F.coeff(:,:,testID));
    componentsX = cell(1,2); componentsY = componentsX;
    maxMagnitude = 0;
    lineX = cell(1,2); lineY = lineX;
    mid = (numel(x)+1)/2;
    for row = 1:2
        G = pair{row};
        A = display_interpolant(G,x);
        V = [G.FEM.U(:,index) G.proposedU(:,index,1) G.proposedU(:,index,2)];
        ux = [U(1:2:end) A*V(1:2:end,:)];
        uy = [U(2:2:end) A*V(2:2:end,:)];
        componentsX{row} = ux; componentsY{row} = uy;
        maxMagnitude = max(maxMagnitude,max(hypot(ux(:),uy(:))));
        lineX{row} = ux(mid:numel(x):end,:);
        lineY{row} = uy(mid:numel(x):end,:);
    end
    bg = canvas(fig,1380,1060);
    ink = [0.05 0.16 0.25]; muted = [0.22 0.32 0.40];
    heading = sprintf('%s mesh   /   Displacement field   /   Test %d of %d', ...
        pair{1}.shapeName,index,numel(F.test));
    label(bg,56,35,heading,18*scale,ink,'left','bold');
    refMax = max(hypot(U(1:2:end),U(2:2:end)));
    shift = 0;
    top = maxMagnitude;
    shade = 'linear';
    if maxMagnitude>3*refMax
        % A few large values should not obscure the analytical field.
        % The shared color key is labelled in physical displacement units.
        shift = refMax/20;
        top = log1p(maxMagnitude/shift);
        shade = 'shifted log';
    end
    note = sprintf(['Polynomial %d   /   Training noise 0%%   /   ' ...
        'Color shows magnitude (%s scale). Arrows show direction only.'],testID,shade);
    label(bg,56,73,note,11.5*scale,muted,'left','normal');
    cols = {'Analytical','FEM','Proposed, m = 30','Proposed, m = 50'};
    fieldX = [0.073 0.289 0.505 0.721];
    ww = 0.172;
    hh = ww*1380/1060;
    set(fig,'Colormap',field_colors());
    a = 7:12:numel(x)-6;
    arrowLength = 0.059;
    for col = 1:4
        label(bg,1380*(fieldX(col)+ww/2),119,cols{col},12.3*scale,ink,'center','bold');
        for row = 1:2
            ux = reshape(componentsX{row}(:,col),size(X));
            uy = reshape(componentsY{row}(:,col),size(X));
            pos = [fieldX(col) 0.641-(row-1)*0.27 ww hh];
            ax = axes('Parent',fig,'Position',pos);
            mag = hypot(ux,uy);
            values = mag;
            if shift>0, values = log1p(mag/shift); end
            imagesc(ax,[0 1],[0 1],values,[0 top]);
            set(ax,'YDir','normal');
            hold(ax,'on');
            % Normalize direction vectors without altering the magnitude map.
            amp = mag(a,a);
            amp(amp<=100*eps(maxMagnitude)) = inf;
            dx = arrowLength*ux(a,a)./amp;
            dy = arrowLength*uy(a,a)./amp;
            for pass = 1:2
                c = [1 1 1]; lw = 1.8;
                if pass==2, c = [0.055 0.13 0.22]; lw = 0.78; end
                quiver(ax,X(a,a)-dx/2,Y(a,a)-dy/2,dx,dy,0, ...
                    'Color',c,'LineWidth',lw*scale,'MaxHeadSize',0.27);
            end
            set(ax,'XLim',[0 1],'YLim',[0 1],'XTick',[0 0.5 1],'YTick',[0 0.5 1], ...
                'Box','on','FontSize',9*scale,'DataAspectRatio',[1 1 1],'Layer','top');
            if col==1
                ylabel(ax,sprintf('N = %d',pair{row}.N),'FontSize',11.5*scale,'FontWeight','bold');
            end
        end
    end
    label(bg,1291,192,'|u|',12*scale,ink,'center','bold');
    color_key(fig,[0.923 0.413 0.014 0.379],top,true,scale,shift);

    % Selected-test errors remain available in CSV tables and Figure 6.
    % Keep Figure 5 free of numerical error labels to avoid overlap.
    rule(bg,[55 1325],[719 719],[0.77 0.83 0.85],0.9);
    label(bg,55,752,'Profiles at y = 0.5',13.5*scale,ink,'left','bold');
    colors = [0.055 0.13 0.22;0.86 0.33 0.10;0.00 0.46 0.51;0.47 0.27 0.65];
    styles = {'-','--','-','-'};
    markers = {'none','none','o','s'};
    legendX = [425 632 792 1070];
    for j = 1:4
        xx = legendX(j);
        line('Parent',bg,'XData',[xx xx+49],'YData',[752 752], ...
            'Color',colors(j,:),'LineStyle',styles{j},'LineWidth',2*scale);
        if j>=3
            line('Parent',bg,'XData',xx+25,'YData',752,'Marker',markers{j}, ...
                'MarkerSize',4.5*scale,'Color',colors(j,:),'MarkerFaceColor','w','LineWidth',1.1*scale);
        end
        label(bg,xx+59,752,cols{j},10.8*scale,colors(j,:),'left','bold');
    end
    profileX = [0.071 0.314 0.557 0.800];
    for col = 1:4
        level = ceil(col/2);
        if mod(col,2)==1
            v = lineX{level}; both = [lineX{1};lineX{2}]; component = 'u_x';
        else
            v = lineY{level}; both = [lineY{1};lineY{2}]; component = 'u_y';
        end
        ax = axes('Parent',fig,'Position',[profileX(col) 0.061 0.176 0.151]);
        hold(ax,'on');
        if min(v(:))<0 && max(v(:))>0
            rule(ax,[0 1],[0 0],[0.78 0.81 0.83],0.7);
        end
        for j = 1:4
            plot(ax,x,v(:,j),'Color',colors(j,:),'LineStyle',styles{j}, ...
                'LineWidth',1.8*scale);
            if j>=3
                pts = 6*(j-3)+1:12:numel(x);
                plot(ax,x(pts),v(pts,j),'LineStyle','none','Marker',markers{j}, ...
                    'MarkerSize',3.8*scale,'MarkerFaceColor','w', ...
                    'Color',colors(j,:),'LineWidth',1.0*scale);
            end
        end
        lim = [min(both(:)) max(both(:))];
        pad = 0.09*max(diff(lim),eps);
        set(ax,'XLim',[0 1],'YLim',lim+[-pad pad],'XTick',[0 0.5 1], ...
            'FontSize',9*scale,'Box','on','TickDir','out');
        title(ax,sprintf('%s    N = %d',component,pair{level}.N), ...
            'Interpreter','tex','FontSize',11.3*scale);
        xlabel(ax,'x','FontSize',10*scale);
    end
end

function W = display_interpolant(G,x,y)
    % Locate each display point in an original cell. On a shared edge both
    % cells give the same linear trace. Invert the Q1 map by Newton steps.
    if nargin<3, y=x; end
    [X,Y] = meshgrid(x,y);
    P = [X(:) Y(:)];
    n = size(P,1);
    done = false(n,1);
    ids = ones(n,4);
    phi = zeros(n,4);
    tol = 1e-10;
    for k = 1:numel(G.T)
        v = G.T{k};
        Q = G.P(v,:);
        col = find(x>=min(Q(:,1))-tol & x<=max(Q(:,1))+tol);
        row = find(y>=min(Q(:,2))-tol & y<=max(Q(:,2))+tol);
        if isempty(col) || isempty(row), continue; end
        idx = bsxfun(@plus,row(:),numel(y)*(col(:)'-1));
        idx = idx(:);
        idx = idx(~done(idx));
        if isempty(idx), continue; end
        b = bsxfun(@minus,P(idx,:),Q(1,:));
        a = Q(2,:)-Q(1,:);
        c = Q(end,:)-Q(1,:);
        if numel(v)==3
            local = b/[a;c];
            p = [1-sum(local,2) local];
        else
            d = Q(3,:)-Q(2,:)-Q(4,:)+Q(1,:);
            r = 0.5*ones(size(idx)); s = r;
            for it = 1:12
                err = r*a+s*c+(r.*s)*d-b;
                if max(abs(err(:)))<1e-13, break; end
                dr = bsxfun(@plus,a,s*d);
                ds = bsxfun(@plus,c,r*d);
                detJ = dr(:,1).*ds(:,2)-dr(:,2).*ds(:,1);
                detJ(abs(detJ)<realmin) = nan;
                r = r-(err(:,1).*ds(:,2)-err(:,2).*ds(:,1))./detJ;
                s = s-(err(:,2).*dr(:,1)-err(:,1).*dr(:,2))./detJ;
            end
            p = [(1-r).*(1-s) r.*(1-s) r.*s (1-r).*s];
        end
        inside = all(p>=-tol & p<=1+tol,2) & max(abs(p*Q-P(idx,:)),[],2)<tol;
        take = idx(inside);
        if isempty(take), continue; end
        ids(take,1:numel(v)) = repmat(v,numel(take),1);
        phi(take,1:numel(v)) = p(inside,:);
        done(take) = true;
    end
    assert(all(done),'Uncovered display points.');
    W = sparse(repmat((1:n)',4,1),ids(:),phi(:),n,G.N);
    assert(norm(W*G.P-P,inf)<1e-8 && norm(sum(W,2)-1,inf)<1e-8, ...
        'Invalid field interpolation.');
end


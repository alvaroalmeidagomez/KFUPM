function results = elasticity_unit_disk(N, opts)
% Solve elasticity on a unit disk using two loads per weight distribution.
% Run: results = elasticity_unit_disk(N, opts)
% Only N is requested. Five noise levels are tested automatically.
% Options: deformationScale, plot. Physical data are fixed as in the paper.
% Full nodal data are stored in results, not printed on screen.
% U(:,:,s) and Umeasured(:,:,s) store loading experiment s (s = 1,2).
% Inverse residuals and displacement noise are RMS values over the loads.

    if nargin < 1 || isempty(N)
        N = input('Total number of points [160]: ');
        if isempty(N), N = 160; end
    end
    if nargin < 2 || isempty(opts), opts = struct(); end
    noiseLevels = [0 0.1 1 5 10];
    validateattributes(N, {'numeric'}, {'scalar','real','finite','integer'});
    if N < 40
        error(['N = %d is too small. Use N >= 40 so that at least ', ...
               '4 vertices lie on the boundary (10%% of N).'], N);
    end
    

    rng(1);
    lambda = 1; mu = 1;
    doPlot = opt_value(opts, 'plot', true);
    deformationScale = opt_value(opts, 'deformationScale', 1);
    if isempty(deformationScale), deformationScale=1; end
    if ~isempty(deformationScale)
        validateattributes(deformationScale, {'numeric'}, {'scalar','real','finite','positive'});
    end

    %------------------------------------------------------------------
    % Geometry
    %------------------------------------------------------------------
    [pts, isBoundary] = unit_disk_mesh(N);
    k0 = size(pts, 1);
    nBoundary = nnz(isBoundary);

    y = pts(:, 2);
    isDirichlet = isBoundary & (y > 1e-10);
    isNeumann   = isBoundary & ~isDirichlet;

    if nnz(isDirichlet) < 2
        error('The Dirichlet boundary has fewer than 2 vertices.');
    end
    if nnz(isNeumann) < 1
        error('The Neumann boundary is empty.');
    end

    DT = delaunayTriangulation(pts);
    triangles = DT.ConnectivityList;
    areas = triangle_areas(pts, triangles);
    hull = DT.convexHull();
    if hull(1) == hull(end)
        hull = hull(1:end-1);
    end
    if numel(hull) ~= nBoundary || any(~isBoundary(hull))
        warning(['The convex hull does not coincide with the vertices ', ...
                 'prescribed on the unit circle.']);
    end

    domainArea = sum(areas);
    [Vproposed, Aproposed, neumannLength] = proposed_weights( ...
        pts, triangles, areas, hull, isNeumann);
    if neumannLength <= 0, error('No discrete Neumann edges.'); end
    [Vradial, Aradial] = radial_weights(pts, domainArea, Aproposed);

    bodyForces = [0, -0.05; 0.05, 0];
    nExperiments = size(bodyForces, 1);
    fNod = zeros(N, 2, nExperiments);
    for s = 1:nExperiments
        fNod(:,:,s) = repmat(bodyForces(s,:), N, 1);
    end
    tNod = zeros(N, 2);
    tNod(isNeumann, :) = repmat([0, -0.10], nnz(isNeumann), 1);
    uBar = zeros(N, 2);
    assert(k0 == N, 'The mesh must have N vertices.');
    assert(abs(sum(Vproposed)-domainArea) < 1e-10);
    assert(abs(sum(Vradial)-domainArea) < 1e-10);
    assert(all(Vradial > 0), 'Radial volume weights must be positive.');
    assert(isequal(Aproposed,Aradial));
    assert(abs(sum(Aproposed)-neumannLength) < 1e-10);

    %------------------------------------------------------------------
    % Combinatorial gradient (independent of the weights)
    %------------------------------------------------------------------
    neighbors = adjacency_lists(DT.edges(), k0);
    P = build_gradient_operators(pts, neighbors);

    gradientError = gradient_identity_error(pts, P);
    if gradientError > 1e-6
        warning(['Discrete gradient of u(x) = x: max error %.3e. ', ...
                 'Some vertex stencils are geometrically degenerate.'], ...
                 gradientError);
    end

    geometry.pts = pts;
    geometry.triangles = triangles;
    geometry.hull = hull;
    geometry.isBoundary = isBoundary;
    geometry.isDirichlet = isDirichlet;
    geometry.isNeumann = isNeumann;
    geometry.area = domainArea;
    geometry.neumannLength = neumannLength;
    geometry.gradient = P;
    geometry.gradientIdentityError = gradientError;

    results.geometry = geometry;
    results.parameters = struct('N',N,'noiseLevels',noiseLevels,'lambda',lambda, ...
        'mu',mu,'radialAlpha',5,'randomSeed',1,'bodyForce',fNod, ...
        'nExperiments',nExperiments,'bodyForces',bodyForces, ...
        'traction',tNod,'dirichlet',uBar,'boundaryPercent',100*nBoundary/N);
    results.parameterTable = table(N,nBoundary,nExperiments,lambda,mu,domainArea,neumannLength);
    results.loadTable = table((1:nExperiments)',bodyForces(:,1),bodyForces(:,2), ...
        'VariableNames',{'Experiment','Fx','Fy'});
    inputTables = cell(nExperiments,1);
    for s = 1:nExperiments
        inputTables{s} = table(repmat(s,N,1),pts(:,1),pts(:,2),isDirichlet,isNeumann, ...
            fNod(:,1,s),fNod(:,2,s),tNod(:,1),tNod(:,2), ...
            'VariableNames',{'Experiment','X','Y','Dirichlet','Neumann','Fx','Fy','Tx','Ty'});
    end
    results.inputTable = vertcat(inputTables{:});
    for k=1:numel(noiseLevels)
        noisePercent = noiseLevels(k);
        rng(1);
        geometric = run_example('Geometric',pts,P,Vproposed,Aproposed, ...
            isDirichlet,isNeumann,fNod,tNod,uBar,lambda,mu,domainArea,neumannLength,noisePercent);
        rng(1);
        radial = run_example('Radial',pts,P,Vradial,Aradial, ...
            isDirichlet,isNeumann,fNod,tNod,uBar,lambda,mu,domainArea,neumannLength,noisePercent);
        results.geometric(k)=geometric;
        results.radial(k)=radial;
        row=table(noisePercent,geometric.absoluteErrorV,geometric.absoluteErrorA, ...
            radial.absoluteErrorV,radial.absoluteErrorA, ...
            'VariableNames',{'NoisePercent','GeometricAbsV','GeometricAbsA','RadialAbsV','RadialAbsA'});
        rel=table(noisePercent,geometric.relativeErrorVPercent,geometric.relativeErrorAPercent, ...
            radial.relativeErrorVPercent,radial.relativeErrorAPercent, ...
            'VariableNames',{'NoisePercent','GeometricRelVPercent','GeometricRelAPercent','RadialRelVPercent','RadialRelAPercent'});
        X=[geometric.experimentTable;radial.experimentTable];
        X.Model=[repmat({'Geometric'},nExperiments,1);repmat({'Radial'},nExperiments,1)];
        X.NoisePercent=repmat(noisePercent,height(X),1);
        D=table(noisePercent,geometric.meanRelativeDisplacementPercent,radial.meanRelativeDisplacementPercent, ...
            'VariableNames',{'NoisePercent','GeometricMeanRelUPercent','RadialMeanRelUPercent'});
        if k==1
            results.relativeReport=rel; results.experimentTable=X; results.displacementReport=D;
        else
            results.relativeReport=[results.relativeReport;rel];
            results.experimentTable=[results.experimentTable;X];
            results.displacementReport=[results.displacementReport;D];
        end
        T=[geometric.stabilityTable;radial.stabilityTable];
        T.NoisePercent=repmat(noisePercent,height(T),1);
        E=[geometric.recoveryTable;radial.recoveryTable];
        E.NoisePercent=repmat(noisePercent,height(E),1);
        if k==1
            results.report=row; results.stabilityTable=T; results.recoveryTable=E;
        else
            results.report=[results.report;row];
            results.stabilityTable=[results.stabilityTable;T];
            results.recoveryTable=[results.recoveryTable;E];
        end
    end
    % Experiment 3 uses only weights recovered without noise.
    results.response=recovered_response(geometry,results.geometric(1), ...
        results.radial(1),lambda,mu,fNod,tNod,uBar);
    disp(results.parameterTable); disp(results.loadTable); disp(results.report);
    disp('Relative weight errors (%):'); disp(results.relativeReport);
    disp('Displacement errors and equilibrium residuals per load (relative values in %):'); disp(results.experimentTable);
    disp('Mean relative displacement errors (%):'); disp(results.displacementReport);
    disp('Joint inverse recovery diagnostics:'); disp(results.recoveryTable);
    T=results.stabilityTable;
    disp(T(strcmp(T.data,'Measured'),{'cases','NoisePercent','dimIntersection','trivial','sMin','condition'}));
    disp(results.response.summary);
    disp(results.response.forceComparison);
    if doPlot
        plot_complex_and_weights(geometry,Vproposed,Vradial);
        plot_deformation_and_norm(geometry,results.geometric(1),results.radial(1),deformationScale,results.response);
        plot_inverse_solution(geometry,results.geometric(1),results.radial(1));
        plot_response(geometry,results.response,deformationScale,results.geometric(1),results.radial(1));
    end

end

%======================================================================
% One weight distribution: two forward solves and one joint inverse problem
%======================================================================
function R = run_example(name, pts, P, V, A, isDirichlet, isNeumann, ...
        fNod, tNod, uBar, lambda, mu, domainArea, neumannLength, noisePercent)

    k0 = size(pts, 1);
    m = size(fNod, 3);
    K = assemble_stiffness(P, V, mu, lambda);
    free = find(~isDirichlet);
    U = zeros(k0,2,m);
    Umeasured = zeros(k0,2,m);
    forwardResiduals = zeros(m,1);
    noiseNorms = zeros(m,1);
    displacementNorms = zeros(m,1);
    exactBlocks = cell(m,1);
    measuredBlocks = cell(m,1);

    % Each force produces its own displacement field on the same model.
    % Gaussian directions are independent between loading experiments.
    for s = 1:m
        [Us, forwardResiduals(s)] = solve_forward( ...
            K, V, A, fNod(:,:,s), tNod, uBar, isDirichlet);
        displacementNorms(s) = norm(Us,'fro');
        noiseNorms(s) = noisePercent / 100 * displacementNorms(s);
        noise = zeros(k0,2);
        if noiseNorms(s) > 0
            noise = randn(k0,2);
            noise(isDirichlet,:) = 0;
            noise = noiseNorms(s) * noise / norm(noise,'fro');
        end
        Ums = Us + noise;
        U(:,:,s) = Us;
        Umeasured(:,:,s) = Ums;
        assert(norm(Ums(isDirichlet,:)-Us(isDirichlet,:),'fro') == 0);
        assert(abs(norm(Ums-Us,'fro')-noiseNorms(s)) <= ...
            1e-12*max(1,noiseNorms(s)));
        exactBlocks{s} = build_inverse_matrix( ...
            P, Us, mu, lambda, fNod(:,:,s), tNod, free);
        measuredBlocks{s} = build_inverse_matrix( ...
            P, Ums, mu, lambda, fNod(:,:,s), tNod, free);
    end

    % ||Mhat*z||^2 = (1/m) sum_s ||Mhat_s*z||^2.
    % Geometric and radial models are reconstructed separately.
    exactOperator = vertcat(exactBlocks{:}) / sqrt(m);
    Mmeasured = vertcat(measuredBlocks{:}) / sqrt(m);
    eta = norm(noiseNorms) / sqrt(m);
    [z, inverseResidual, constraintResidual, kernelDimension] = ...
        solve_inverse(Mmeasured, domainArea, neumannLength, isNeumann);
    Vrecovered = z(1:k0);
    Arecovered = z(k0+1:end);

    translation = zeros(2*k0,1);
    translation(1:2:end) = 1;
    R.name = name;
    R.nExperiments = m;
    R.eta = eta; % RMS displacement noise, as in the paper.
    R.noise = Umeasured-U;
    R.actualNoiseNorm = norm(R.noise(:)) / sqrt(m);
    R.noiseNormPerExperiment = noiseNorms;
    R.displacementRMS = norm(displacementNorms) / sqrt(m);
    assert(abs(R.actualNoiseNorm-eta) <= 1e-12*max(1,eta));
    R.noisePercent = noisePercent;
    R.referenceType = 'Discrete forward solutions for two body forces';
    R.K = K;
    R.V = V;
    R.A = A;
    R.U = U;
    R.Umeasured = Umeasured;
    R.displacementNorm = reshape(sqrt(sum(U.^2,2)),k0,m);
    R.V_recovered = Vrecovered;
    R.A_recovered = Arecovered;
    R.errorV = Vrecovered - V;
    R.errorA = Arecovered - A;
    R.forwardResidual = norm(forwardResiduals) / sqrt(m);
    R.forwardResidualPerExperiment = forwardResiduals;
    R.inverseResidual = inverseResidual; % RMS equilibrium residual.
    R.meanSquaredResidual = inverseResidual^2;
    R.constraintResidual = constraintResidual;
    R.rigidResidual = norm(K*translation);
    R.kernelDimension = kernelDimension;
    R.absoluteErrorV = norm(R.errorV,2);
    R.absoluteErrorA = norm(R.errorA,2);
    R.relativeErrorVPercent = relative_percent(R.absoluteErrorV,norm(V,2));
    R.relativeErrorAPercent = relative_percent(R.absoluteErrorA,norm(A,2));
    R.maxErrorV = max(abs(R.errorV));
    R.maxErrorA = max(abs(R.errorA));
    R.equilibriumResidual = norm(exactOperator * [V; A]);
    [R.stabilityTable, R.recoveryTable, R.inverseDiagnostics] = ...
        inverse_diagnostics(name, exactOperator, Mmeasured, isNeumann, ...
        [V; A], z, eta);
    R.inverseDiagnostics.exactBlocks = exactBlocks;
    R.inverseDiagnostics.measuredBlocks = measuredBlocks;
    R.inverseDiagnostics.nExperiments = m;
    R.epsilon = zeros(2,2,k0,m);
    R.sigma = zeros(2,2,k0,m);
    R.measuredStrain = zeros(2,2,k0,m);
    R.measuredStress = zeros(2,2,k0,m);
    R.deformed = zeros(k0,2,m);
    fieldTables = cell(m,1);
    exactResiduals = zeros(m,1);
    inverseResiduals = zeros(m,1);
    for s = 1:m
        [Es,Ss] = strain_and_stress(P,U(:,:,s),mu,lambda);
        [Ems,Sms] = strain_and_stress(P,Umeasured(:,:,s),mu,lambda);
        R.epsilon(:,:,:,s) = Es;
        R.sigma(:,:,:,s) = Ss;
        R.measuredStrain(:,:,:,s) = Ems;
        R.measuredStress(:,:,:,s) = Sms;
        R.deformed(:,:,s) = pts + U(:,:,s);
        Ts = field_table(pts,P,U(:,:,s),Umeasured(:,:,s),Es,Ss, ...
            V,A,Vrecovered,Arecovered);
        Ts.Experiment = repmat(s,k0,1);
        fieldTables{s} = Ts;
        exactResiduals(s) = norm(exactBlocks{s}*[V;A]);
        inverseResiduals(s) = norm(measuredBlocks{s}*z);
    end
    R.fields = vertcat(fieldTables{:});
    R.equilibriumResidualPerExperiment = exactResiduals;
    R.inverseResidualPerExperiment = inverseResiduals;
    R.experimentTable = table((1:m)',displacementNorms,noiseNorms, ...
        forwardResiduals,exactResiduals,inverseResiduals, ...
        'VariableNames',{'Experiment','DisplacementNorm','NoiseNorm', ...
        'ForwardResidual','ExactResidual','RecoveredResidual'});
    relU=zeros(m,1); relForward=relU; relExact=relU; relInverse=relU;
    for s=1:m
        relU(s)=relative_percent(norm(Umeasured(:,:,s)-U(:,:,s),'fro'),displacementNorms(s));
        load0=V.*fNod(:,:,s)+A.*tNod;
        loadR=Vrecovered.*fNod(:,:,s)+Arecovered.*tNod;
        relForward(s)=relative_percent(forwardResiduals(s),norm(load0(free,:),'fro'));
        relExact(s)=relative_percent(exactResiduals(s),norm(load0(free,:),'fro'));
        relInverse(s)=relative_percent(inverseResiduals(s),norm(loadR(free,:),'fro'));
    end
    R.experimentTable.RelativeUPercent=relU;
    R.experimentTable.RelativeForwardResidualPercent=relForward;
    R.experimentTable.RelativeExactResidualPercent=relExact;
    R.experimentTable.RelativeRecoveredResidualPercent=relInverse;
    R.meanRelativeDisplacementPercent=mean(relU);
    assert(abs(R.meanSquaredResidual-mean(inverseResiduals.^2)) <= ...
        1e-12*max(1,R.meanSquaredResidual));
end

% Mesh generation
function [pts, isBoundary] = unit_disk_mesh(N)
    nBoundary = round(0.10 * N);
    if nBoundary < 4
        error('N = %d produces only %d boundary vertices.', N, nBoundary);
    end
    nInterior = N - nBoundary;

    % Half-step offset: the sample is regular. If nBoundary is even, no
    % vertex lies exactly on y = 0. If nBoundary is odd, the vertex (-1, 0)
    % has y = 0 and is classified as Neumann.
    theta = ((0:nBoundary-1).' + 0.5) * (2 * pi / nBoundary);
    boundary = [cos(theta), sin(theta)];
    interior = regular_interior(nInterior, boundary);
    pts = [boundary; interior];
    if size(unique(pts, 'rows'), 1) ~= size(pts, 1)
        error('The mesh contains duplicated vertices.');
    end

    isBoundary = false(size(pts, 1), 1);
    isBoundary(1:nBoundary) = true;
end

function pts = regular_interior(nInterior, poly)
% Regular Cartesian lattice inside the counterclockwise polygon `poly`.
    if nInterior <= 0
        pts = zeros(0, 2);
        return;
    end

    radius = max(sqrt(sum(poly.^2, 2)));
    h0 = radius * sqrt(pi / nInterior);
    best = zeros(0, 2);
    bestKey = [inf, 1, inf];
    bestSpacing = h0;

    for scale = linspace(0.35, 2.2, 160)
        spacing = h0 * scale;
        n = floor(radius / spacing);
        coords = (-n:n) * spacing;
        [X, Y] = meshgrid(coords, coords);
        candidates = [X(:), Y(:)];
        mask = in_convex_polygon(candidates, poly, 0.35 * spacing);
        P = candidates(mask, :);
        nP = size(P, 1);
        key = [abs(nP - nInterior), double(nP < nInterior), abs(spacing - h0)];
        if key(1) < bestKey(1) || ...
                (key(1) == bestKey(1) && key(2) < bestKey(2)) || ...
                (key(1) == bestKey(1) && key(2) == bestKey(2) && key(3) < bestKey(3))
            bestKey = key;
            best = P;
            bestSpacing = spacing;
        end
        if nP == nInterior
            pts = P;
            return;
        end
    end

    % Select exactly the requested number from one Cartesian lattice.
    spacing=bestSpacing;
    pts=best;
    while size(pts,1)<nInterior
        spacing=0.98*spacing;
        n=floor(radius/spacing);
        coords=(-n:n)*spacing;
        [X,Y]=meshgrid(coords,coords);
        candidates=[X(:),Y(:)];
        pts=candidates(in_convex_polygon(candidates,poly,0.35*spacing),:);
    end
    [~,order]=sort(sum(pts.^2,2),'ascend');
    pts=pts(order(1:nInterior),:);
end

function mask = in_convex_polygon(pts, poly, margin)
% Strict interior of a counterclockwise convex polygon.
    n = size(poly, 1);
    mask = true(size(pts, 1), 1);
    for e = 1:n
        a = poly(e, :);
        b = poly(mod(e, n) + 1, :);
        edge = b - a;
        edgeLength = hypot(edge(1), edge(2));
        cross = edge(1) * (pts(:, 2) - a(2)) - edge(2) * (pts(:, 1) - a(1));
        mask = mask & (cross >= margin * edgeLength);
    end
end

function neighbors = adjacency_lists(edges, k0)
    degree = accumarray(edges(:), 1, [k0, 1]);
    neighbors = cell(k0, 1);
    for i = 1:k0
        neighbors{i} = zeros(1, degree(i));
    end
    cursor = ones(k0, 1);
    for e = 1:size(edges, 1)
        i = edges(e, 1);
        j = edges(e, 2);
        neighbors{i}(cursor(i)) = j;
        neighbors{j}(cursor(j)) = i;
        cursor(i) = cursor(i) + 1;
        cursor(j) = cursor(j) + 1;
    end
end

function areas = triangle_areas(pts, triangles)
    a = pts(triangles(:, 1), :);
    b = pts(triangles(:, 2), :);
    c = pts(triangles(:, 3), :);
    areas = 0.5 * abs( ...
        (b(:, 1) - a(:, 1)) .* (c(:, 2) - a(:, 2)) - ...
        (c(:, 1) - a(:, 1)) .* (b(:, 2) - a(:, 2)));
end

%======================================================================
% Weights
%======================================================================
function [V, A, neumannLength] = proposed_weights(pts, triangles, areas, hull, isNeumann)
% Proposed quadrature: distribute each cell measure uniformly among the
% vertices of that cell. The same rule is used on Neumann boundary edges.
    k0 = size(pts, 1);
    V = zeros(k0, 1);
    for t = 1:size(triangles, 1)
        V(triangles(t, :)) = V(triangles(t, :)) + areas(t) / 3;
    end

    A = zeros(k0, 1);
    neumannLength = 0;
    nHull = numel(hull);
    for e = 1:nHull
        i = hull(e);
        j = hull(mod(e, nHull) + 1);
        if isNeumann(i) && isNeumann(j)
            edgeLength = norm(pts(i, :) - pts(j, :));
            A(i) = A(i) + 0.5 * edgeLength;
            A(j) = A(j) + 0.5 * edgeLength;
            neumannLength = neumannLength + edgeLength;
        end
    end
end

function [V, A] = radial_weights(pts, domainArea, Aproposed)
% Gaussian radial density concentrated near the origin.
% Keep the total area and the Neumann weights unchanged.
    r2 = sum(pts.^2, 2);
    w = exp(-5 * r2);
    V = domainArea * w / sum(w);
    A = Aproposed;
end

%======================================================================
% Discrete operators and forward problem
%======================================================================
function P = build_gradient_operators(pts, neighbors)
% P(:,:,j) is the k0 x 2 matrix such that grad u(v_j) = U.' * P(:,:,j),
% where U(i,:) = u(v_i).'. This is the min-norm solution of the local
% weighted least-squares problem on the edge neighbors of v_j:
%   grad = B * pinv(C),
%   C = sum_i a_ij (v_i - v_j) (v_i - v_j).',
%   B = sum_i a_ij (u_i - u_j) (v_i - v_j).'.
    k0 = size(pts, 1);
    P = zeros(k0, 2, k0);
    for j = 1:k0
        nb = neighbors{j};
        if isempty(nb)
            continue;
        end
        dX = pts(nb, :) - pts(j, :);
        metric = dX.' * dX;
        rows = dX * pinv(metric);
        P(nb, :, j) = rows;
        P(j, :, j) = -sum(rows, 1);
    end
end

function err = gradient_identity_error(pts, P)
    err = 0;
    identity = eye(2);
    for j = 1:size(pts, 1)
        G = pts.' * P(:, :, j);
        err = max(err, norm(G - identity));
    end
end

function K = assemble_stiffness(P, V, mu, lambda)
% Local block from the matrix form of the discrete weak formulation:
%   K_iq^(j) = mu (p_i p_q.') I + mu (p_q.' p_i) + lambda (p_i.' p_q)
%   K_iq     = sum_j V_j K_iq^(j)
% p_i is row i of P(:,:,j), a 1 x 2 vector.
    k0 = size(P, 1);
    n = 2;
    nDof = n * k0;
    capacity = 0;
    for j = 1:k0
        m = nnz(any(P(:, :, j) ~= 0, 2)) + 1;
        capacity = capacity + 4 * m * m;
    end
    rows = zeros(capacity, 1);
    cols = zeros(capacity, 1);
    vals = zeros(capacity, 1);
    ptr = 0;
    eye2 = eye(n);

    for j = 1:k0
        if V(j) == 0
            continue;
        end
        Pj = P(:, :, j);
        idx = find(any(Pj ~= 0, 2));
        if ~any(idx == j)
            idx = [idx; j]; %#ok<AGROW>
        end
        m = numel(idx);
        pj = Pj(idx, :);
        for a = 1:m
            piRow = pj(a, :);
            for b = 1:m
                pq = pj(b, :);
                block = V(j) * ( ...
                    mu * (piRow * pq.') * eye2 ...
                    + mu * (pq.' * piRow) ...
                    + lambda * (piRow.' * pq));
                row0 = 2 * idx(a) - 1;
                col0 = 2 * idx(b) - 1;
                for alpha = 0:1
                    for beta = 0:1
                        ptr = ptr + 1;
                        rows(ptr) = row0 + alpha;
                        cols(ptr) = col0 + beta;
                        vals(ptr) = block(alpha + 1, beta + 1);
                    end
                end
            end
        end
    end

    K = sparse(rows(1:ptr), cols(1:ptr), vals(1:ptr), nDof, nDof);
    K = (K + K.') / 2;
end

function [U, forwardResidual] = solve_forward(K, V, A, fNod, tNod, uBar, isDirichlet)
% K_FF U_F = b_F - K_FD U_D,
% U_F = pinv(K_FF) * rhs  (minimum-norm least squares).
    k0 = numel(V);
    load = zeros(2 * k0, 1);
    load(1:2:end) = V .* fNod(:, 1) + A .* tNod(:, 1);
    load(2:2:end) = V .* fNod(:, 2) + A .* tNod(:, 2);

    free = find(~isDirichlet);
    diri = find(isDirichlet);
    freeDofs = interleaved_dofs(free);
    diriDofs = interleaved_dofs(diri);

    uD = zeros(numel(diriDofs), 1);
    uD(1:2:end) = uBar(diri, 1);
    uD(2:2:end) = uBar(diri, 2);

    rhs = load(freeDofs) - K(freeDofs, diriDofs) * uD;
    Kff = K(freeDofs, freeDofs);
    % Check whether the free stiffness matrix has a unique solution.
    [~,flag] = chol(Kff);
    if flag ~= 0 || rcond(full(Kff)) < 1e-12
        warning('Free stiffness is singular or ill-conditioned; using minimum-norm solution.');
        uF = minnorm_solve(Kff,rhs);
    else
        uF = Kff \ rhs;
    end
    forwardResidual = norm(Kff * uF - rhs);

    U = zeros(k0, 2);
    U(diri, :) = uBar(diri, :);
    U(free, 1) = uF(1:2:end);
    U(free, 2) = uF(2:2:end);
end

function dof = interleaved_dofs(vertices)
    dof = zeros(2 * numel(vertices), 1);
    dof(1:2:end) = 2 * vertices - 1;
    dof(2:2:end) = 2 * vertices;
end

function x = minnorm_solve(A, b)
% Minimum-norm solution of min ||A x - b||_2, equal to pinv(A) * b.
    n = size(A, 1);
    m = size(A, 2);
    if issparse(A) && n <= 2500 && m <= 2500
        A = full(A);
    end
    if exist('lsqminnorm', 'file') == 2
        x = lsqminnorm(A, b);
    elseif ~issparse(A)
        x = pinv(A) * b;
    else
        x = pinv(full(A)) * b;
    end
end

function [epsilon, sigma] = strain_and_stress(P, U, mu, lambda)
    k0 = size(U, 1);
    epsilon = zeros(2, 2, k0);
    sigma = zeros(2, 2, k0);
    identity = eye(2);
    for j = 1:k0
        G = U.' * P(:, :, j);
        epsilon(:, :, j) = 0.5 * (G + G.');
        sigma(:, :, j) = 2 * mu * epsilon(:, :, j) ...
            + lambda * trace(epsilon(:, :, j)) * identity;
    end
end

%======================================================================
% Inverse problem
%======================================================================
function M = build_inverse_matrix(P, U, mu, lambda, fNod, tNod, free)
% Block row i of M z is the nodal equilibrium residual
%   sum_j V_j g_ij - V_i f(v_i) - A_i t(v_i),
% with g_ij = sigma(v_j) * p_i.' and z = [V; A].
    k0 = size(U, 1);
    nFree = numel(free);
    M = zeros(2 * nFree, 2 * k0);
    identity = eye(2);

    for j = 1:k0
        G = U.' * P(:, :, j);
        stress = mu * (G + G.') + lambda * trace(G) * identity;
        Pj = P(:, :, j);
        for a = 1:nFree
            i = free(a);
            nodalForce = stress * Pj(i, :).';
            rowRange = 2 * a - 1:2 * a;
            M(rowRange, j) = M(rowRange, j) + nodalForce;
        end
    end

    for a = 1:nFree
        i = free(a);
        rowRange = 2 * a - 1:2 * a;
        M(rowRange, i) = M(rowRange, i) - fNod(i, :).';
        M(rowRange, k0 + i) = M(rowRange, k0 + i) - tNod(i, :).';
    end
end

function [z, inverseResidual, constraintResidual, kernelDimension] = ...
        solve_inverse(M, domainArea, neumannLength, isNeumann)
% min ||M z||_2^2
% subject to sum(V) = |X|, sum(A) = |Gamma_N|, A_i = 0 off Neumann, z >= 0.
%
% Always solve the convex quadratic program with interior point.
    k0 = numel(isNeumann);
    nFixed = k0 - nnz(isNeumann);
    H = zeros(2 + nFixed, 2 * k0);
    c = zeros(2 + nFixed, 1);
    H(1, 1:k0) = 1;
    c(1) = domainArea;
    H(2, k0+1:end) = 1;
    c(2) = neumannLength;
    row = 3;
    for i = 1:k0
        if ~isNeumann(i)
            H(row, k0 + i) = 1;
            row = row + 1;
        end
    end

    % Remove boundary weights that are fixed to zero.
    active = [true(k0,1); isNeumann(:)];
    Mr = M(:,active);
    Hr = H(1:2,active);
    if exist('quadprog','file') ~= 2
        error('Optimization Toolbox with quadprog is required.');
    end
    % Scale the objective without changing its minimizer.
    objectiveScale = max(norm(Mr,'fro')^2,eps);
    QP = 2*(Mr.'*Mr)/objectiveScale;
    QP = (QP+QP.')/2;
    options = optimoptions('quadprog','Algorithm','interior-point-convex', ...
        'Display','off','OptimalityTolerance',1e-12,'ConstraintTolerance',1e-10, ...
        'MaxIterations',1000);
    [zr,~,exitFlag] = quadprog(QP,zeros(nnz(active),1),[],[], ...
        Hr,c(1:2),zeros(nnz(active),1),[],[],options);
    if exitFlag <= 0
        error('quadprog did not converge (exit flag = %d).',exitFlag);
    end
    z=zeros(2*k0,1); z(active)=zr;
    scale=max(1,max(abs(c)));
    z(abs(z) < 1e-12 * scale) = 0;
    z(z < 0 & z > -1e-9 * scale) = 0;

    if any(z < -1e-9 * scale) || norm(H*z-c) > 1e-7 * scale
        error('The recovered weights do not satisfy the constraints.');
    end
    inverseResidual = norm(M * z);
    constraintResidual = norm(H * z - c);
    nullSpace = null(H);
    if isempty(nullSpace)
        kernelDimension = 0;
    else
        kernelDimension = max(0, size(nullSpace, 2) - rank(M * nullSpace));
    end
end

%======================================================================
% Parameters
%======================================================================
function value = opt_value(opts, name, defaultValue)
    if isstruct(opts) && isfield(opts, name) && ~isempty(opts.(name))
        value = opts.(name);
    else
        value = defaultValue;
    end
end

%======================================================================
% Figures
%======================================================================
function plot_complex_and_weights(geometry, Vproposed, Vradial)
    figure(1); clf;
    set(gcf, 'Name', 'Cell complex and weights', 'Color', 'w', ...
        'NumberTitle', 'off', 'Units', 'normalized', 'OuterPosition', [0 0 1 1]);
    pts = geometry.pts;

    subplot(1, 3, 1);
    patch('Faces', geometry.triangles, 'Vertices', pts, ...
        'FaceColor', [0.93 0.94 0.95], ...
        'EdgeColor', [0.35 0.38 0.42], ...
        'LineWidth', 0.4, ...
        'HandleVisibility', 'off');
    hold on;
    draw_boundary_types(geometry,pts);
    axis equal tight; box on;
    xlabel('x'); ylabel('y');
    title(sprintf('Cell complex, N = %d', size(pts, 1)));
    legend('Location', 'southoutside', 'Orientation', 'horizontal');

    weightLimits = shared_limits([Vproposed; Vradial]);
    subplot(1, 3, 2);
    paint_scalar(geometry, pts, Vproposed, weightLimits);
    title('Geometric volume weights');
    finish_disk_axis();

    subplot(1, 3, 3);
    paint_scalar(geometry, pts, Vradial, weightLimits);
    title('Radial volume weights');
    finish_disk_axis();
    set(findall(gcf,'Type','axes'),'FontSize',12);
end

function plot_deformation_and_norm(geometry, proposed, radial, scale, R)
% One figure for both loads and both weight distributions.
    [normLimits, plotLimits] = common_response_limits(geometry,R,scale,proposed,radial);
    cases = {proposed, radial};
    m = proposed.nExperiments;
    nCols = 2*m;
    figure(2); clf;
    set(gcf,'Name','Forward problem - both loading experiments', ...
        'Color','w','NumberTitle','off','Units','normalized', ...
        'OuterPosition',[0 0 1 1]);
    for j = 1:2
        for experiment = 1:m
            col = (j-1)*m + experiment;
            U = cases{j}.U(:,:,experiment);
            unorm = cases{j}.displacementNorm(:,experiment);
            deformed = geometry.pts + scale * U;
            subplot(2,nCols,col);
            paint_scalar(geometry,deformed,unorm,normLimits);
            hold on;
            draw_reference_boundary(geometry);
            axis equal; axis(plotLimits); box on;
            xlabel('x'); ylabel('y');
            title(sprintf('%s: deformation, load %d',cases{j}.name,experiment));
            subplot(2,nCols,nCols+col);
            paint_scalar(geometry,geometry.pts,unorm,normLimits);
            axis equal; axis([-1.05 1.05 -1.05 1.05]); box on;
            xlabel('x'); ylabel('y');
            title(sprintf('%s: ||u||_2, load %d, max = %.3e', ...
                cases{j}.name,experiment,max(unorm)));
        end
    end
end

function plot_inverse_solution(g, proposed, radial)
% Show recovered volume weights and pointwise absolute/relative errors.
    figure(3); clf;
    set(gcf,'Name','Joint inverse problem - two loads, 0 percent noise','Color','w', ...
        'NumberTitle','off','Units','normalized','OuterPosition',[0 0 1 1]);
    cases={proposed,radial};
    rel=cell(2,1);
    for j=1:2
        R=cases{j};
        rel{j}=NaN(size(R.V));
        valid=abs(R.V)>0;
        rel{j}(valid)=100*abs(R.errorV(valid))./abs(R.V(valid));
    end
    vl=shared_limits([0;proposed.V_recovered;radial.V_recovered]);
    ev=shared_limits([0;abs(proposed.errorV);abs(radial.errorV)]);
    rv=shared_limits([0;rel{1};rel{2}]);
    for j=1:2
        R=cases{j};
        subplot(2,3,3*j-2);
        paint_inverse_weights(g,R.V_recovered,vl,'V');
        title([R.name ': recovered V']);
        subplot(2,3,3*j-1);
        paint_inverse_weights(g,abs(R.errorV),ev,'Absolute error');
        title({[R.name ': absolute V error'], ...
            sprintf('Global L2 error = %.3e',R.absoluteErrorV)});
        subplot(2,3,3*j);
        paint_inverse_weights(g,rel{j},rv,'Relative error (%)');
        title({[R.name ': relative V error'], ...
            sprintf('Global relative L2 error = %.3e%%',R.relativeErrorVPercent)});
    end
    set(findall(gcf,'Type','axes'),'FontSize',10);
end

function paint_inverse_weights(g,V,vLimits,vLabel)
% Show volume values at all vertices without large boundary circles.
    paint_scalar(g,g.pts,V,vLimits);
    cb=colorbar; ylabel(cb,vLabel);
    axis equal; axis([-1.15 1.15 -1.15 1.15]); box on;
    xlabel('x'); ylabel('y');
end

function paint_scalar(geometry, vertices, values, limits)
    patch('Faces', geometry.triangles, 'Vertices', vertices, ...
        'FaceVertexCData', values(:), ...
        'FaceColor', 'interp', ...
        'EdgeColor', [0.25 0.25 0.25], ...
        'LineWidth', 0.3);
    hold on;
    draw_boundary_types(geometry,vertices);
    colormap(parula);
    if nargin >= 4 && all(isfinite(limits)) && limits(2) > limits(1)
        caxis(limits);
    end
    colorbar;
end

function finish_disk_axis()
    axis equal tight;
    box on;
    xlabel('x');
    ylabel('y');
end

function draw_reference_boundary(geometry)
    hull = [geometry.hull; geometry.hull(1)];
    plot(geometry.pts(hull, 1), geometry.pts(hull, 2), '--', ...
        'Color', [0.15 0.15 0.15], 'LineWidth', 1.0, 'HandleVisibility','off');
end

function limits = shared_limits(values)
    values = values(:);
    values = values(isfinite(values));
    if isempty(values)
        limits = [0, 1];
        return;
    end
    lo = min(values);
    hi = max(values);
    if hi <= lo
        pad = max(1e-8, 0.05 * max(1, abs(lo)));
        limits = [lo - pad, hi + pad];
    else
        limits = [lo, hi];
    end
end

function [T, E, D] = inverse_diagnostics(name, M, Mn, isNeumann, z0, z, eta)
% Check uniqueness and stability on the space of allowed weight changes.
    n = numel(isNeumann);
    H = zeros(2 + nnz(~isNeumann), 2*n);
    H(1,1:n) = 1; H(2,n+1:end) = 1;
    fixed = find(~isNeumann);
    for j = 1:numel(fixed)
        H(j+2,n+fixed(j)) = 1;
    end
    Q = null(H);
    matrices = {M, Mn};
    cases = {name; name};
    data = {'Exact'; 'Measured'};
    rankM = zeros(2,1); rankH = repmat(rank(H),2,1);
    dimM = rankM; dimH = repmat(size(Q,2),2,1);
    dimIntersection = rankM; sMin = rankM; sMax = rankM;
    tolerance = rankM; condition = inf(2,1); stability = condition;
    for j = 1:2
        B = matrices{j}; L = B*Q;
        sv = svd(L);
        sMax(j) = max([0; sv]);
        tolerance(j) = max(size(L))*eps(sMax(j));
        r = sum(sv > tolerance(j));
        rankM(j) = rank(B); dimM(j) = 2*n-rankM(j);
        dimIntersection(j) = size(Q,2)-r;
        if dimIntersection(j)==0 && ~isempty(sv)
            sMin(j) = min(sv);
            stability(j) = 1/sMin(j);
            condition(j) = sMax(j)/sMin(j);
        end
        D.singularValues{j} = sv;
    end
    trivial = dimIntersection==0;
    T = table(cases,data,rankM,rankH,dimM,dimH,dimIntersection, ...
        trivial,sMin,sMax,stability,condition,tolerance);
    deltaM = norm(Mn-M,2);
    actualError = norm(z-z0);
    exactResidual = norm(M*z0);
    bound = inf;
    % Bound valid even if the reference equilibrium residual is not zero.
    if trivial(1)
        bound = (2*exactResidual + deltaM*(norm(z0)+norm(z)))/sMin(1);
    end
    measuredResidual = norm(Mn*z);
    feasibleResidual = norm(H*(z-z0));
    minWeight = min(z);
    E = table({name},eta,deltaM,exactResidual,measuredResidual, ...
        actualError,bound,feasibleResidual,minWeight, ...
        'VariableNames', {'Case','Noise','OperatorChange','ExactResidual', ...
        'MeasuredResidual','AbsoluteWeightError','ErrorBound', ...
        'ConstraintError','MinWeight'});
    E.RelativeWeightErrorPercent=relative_percent(actualError,norm(z0));
    D.M = M; D.MeasuredM = Mn; D.H = H; D.Q = Q;
    D.errorBound = bound;
end

function T = field_table(pts,P,U,Um,E,S,V,A,Vr,Ar)
% Store all reference and measured displacement data at every vertex.
    n = size(pts,1);
    G = zeros(n,4);
    for j = 1:n
        g = U.'*P(:,:,j);
        G(j,:) = [g(1,1),g(1,2),g(2,1),g(2,2)];
    end
    T = table((1:n)',pts(:,1),pts(:,2),U(:,1),U(:,2),Um(:,1),Um(:,2), ...
        pts(:,1)+U(:,1),pts(:,2)+U(:,2),G(:,1),G(:,2),G(:,3),G(:,4), ...
        reshape(E(1,1,:),n,1),reshape(E(1,2,:),n,1),reshape(E(2,2,:),n,1), ...
        reshape(S(1,1,:),n,1),reshape(S(1,2,:),n,1),reshape(S(2,2,:),n,1), ...
        V,A,Vr,Ar,abs(V-Vr),abs(A-Ar), ...
        'VariableNames', {'Vertex','X','Y','Ux','Uy','MeasuredUx','MeasuredUy', ...
        'DeformedX','DeformedY','Grad11','Grad12','Grad21','Grad22', ...
        'Strain11','Strain12','Strain22','Stress11','Stress12','Stress22', ...
        'V','A','RecoveredV','RecoveredA','ErrorV','ErrorA'});
end


function draw_boundary_types(g,p)
% Red: fixed Dirichlet vertices. Blue: Neumann traction vertices.
    hold on;
    d=g.isDirichlet; n=g.isNeumann;
    h1=plot(p(d,1),p(d,2),'o','MarkerSize',4,'MarkerFaceColor',[.8 .1 .1], ...
        'MarkerEdgeColor','k','DisplayName','Dirichlet');
    h2=plot(p(n,1),p(n,2),'o','MarkerSize',4,'MarkerFaceColor',[.1 .4 .9], ...
        'MarkerEdgeColor','k','DisplayName','Neumann');
    legend([h1 h2],'Location','southoutside','Orientation','horizontal');
end


function R = recovered_response(g,geo,rad,lambda,mu,fOriginal,t,uBar)
% Apply a third body force to weights recovered jointly from the two loads.
    p=g.pts; n=size(p,1); m=size(fOriginal,3);
    f = repmat([-0.01, -0.01], n, 1);
    cases={geo,rad};
    free=interleaved_dofs(find(~g.isDirichlet));
    comparisonTables=cell(2,1);
    for j=1:2
        B=cases{j}; V=B.V_recovered; A=B.A_recovered;
        K=assemble_stiffness(g.gradient,V,mu,lambda);
        [U,res]=solve_forward(K,V,A,f,t,uBar,g.isDirichlet);
        C=struct();
        C.Uoriginal=zeros(n,2,m);
        C.originalResidual=zeros(m,1);
        C.originalNorm=zeros(n,m);
        C.forceDifference=zeros(n,m);
        C.absoluteForceDifference=zeros(m,1);
        C.loadDifference=zeros(m,1);
        C.differenceResidual=zeros(m,1);
        for s=1:m
            [Uold,resOld]=solve_forward( ...
                K,V,A,fOriginal(:,:,s),t,uBar,g.isDirichlet);
            C.Uoriginal(:,:,s)=Uold;
            C.originalResidual(s)=resOld;
            C.originalNorm(:,s)=sqrt(sum(Uold.^2,2));
            C.forceDifference(:,s)=sqrt(sum((U-Uold).^2,2));
            C.absoluteForceDifference(s)=norm(U-Uold,'fro');
            deltaLoad=V.*(f-fOriginal(:,:,s));
            deltaLoad=reshape(deltaLoad.',[],1);
            C.loadDifference(s)=norm(deltaLoad(free));
            deltaU=reshape((U-Uold).',[],1);
            C.differenceResidual(s)=norm(K(free,free)*deltaU(free)-deltaLoad(free));
            if C.loadDifference(s)>1e-12 && norm(U-Uold,'fro')<1e-12
                warning('Different loads produced nearly identical displacements. Check stiffness and residuals.');
            end
        end
        Kff=full(K(free,free));
        C.name=B.name; C.V=V; C.A=A; C.U=U;
        C.displacementNorm=sqrt(sum(U.^2,2));
        C.forwardResidual=res;
        Kref=assemble_stiffness(g.gradient,B.V,mu,lambda);
        Uref=solve_forward(Kref,B.V,B.A,f,t,uBar,g.isDirichlet);
        C.referenceU=Uref;
        C.absolutePredictionError=norm(U-Uref,'fro');
        C.relativePredictionErrorPercent=relative_percent(C.absolutePredictionError,norm(Uref,'fro'));
        C.relativeForceDifferencePercent=zeros(m,1);
        for s=1:m
            C.relativeForceDifferencePercent(s)=relative_percent(C.absoluteForceDifference(s),norm(C.Uoriginal(:,:,s),'fro'));
        end
        C.freeNullity=size(Kff,1)-rank(Kff);
        C.reciprocalCondition=rcond(Kff);
        C.dirichletError=norm(U(g.isDirichlet,:)-uBar(g.isDirichlet,:),'fro');
        R.models(j)=C;
        comparisonTables{j}=table(repmat({C.name},m,1),(1:m)', ...
            max(C.originalNorm,[],1)',repmat(max(C.displacementNorm),m,1), ...
            C.absoluteForceDifference,C.loadDifference,C.originalResidual, ...
            repmat(C.forwardResidual,m,1),C.differenceResidual, ...
            'VariableNames',{'Model','Experiment','MaxOriginalU','MaxNewU', ...
            'AbsoluteDifference','LoadDifference','OriginalResidual', ...
            'NewResidual','DifferenceResidual'});
        comparisonTables{j}.RelativeDifferencePercent=C.relativeForceDifferencePercent;
    end
    G=R.models(1); B=R.models(2);
    assert(geo.noisePercent == 0 && rad.noisePercent == 0);
    R.originalForce=fOriginal;
    R.force=f; R.traction=t; R.dirichlet=uBar;
    R.nTrainingExperiments=m;
    R.noisePercent=0;
    R.difference=sqrt(sum((B.U-G.U).^2,2));
    R.D=norm(B.U-G.U,'fro');
    R.summary=table(R.D,max(R.difference),G.forwardResidual,B.forwardResidual, ...
        G.freeNullity,B.freeNullity,G.reciprocalCondition,B.reciprocalCondition, ...
        G.dirichletError,B.dirichletError,'VariableNames', ...
        {'AbsoluteDifference','MaxDifference','GeometricResidual','RadialResidual', ...
        'GeometricNullity','RadialNullity','GeometricRcond','RadialRcond', ...
        'GeometricDirichletError','RadialDirichletError'});
    R.summary.RelativeDifferencePercent=relative_percent(R.D,norm(G.U,'fro'));
    R.summary.GeometricAbsPrediction=G.absolutePredictionError;
    R.summary.GeometricRelPredictionPercent=G.relativePredictionErrorPercent;
    R.summary.RadialAbsPrediction=B.absolutePredictionError;
    R.summary.RadialRelPredictionPercent=B.relativePredictionErrorPercent;
    R.forceComparison=vertcat(comparisonTables{:});
    R.fields=table(p(:,1),p(:,2),f(:,1),f(:,2),G.U(:,1),G.U(:,2), ...
        B.U(:,1),B.U(:,2),R.difference,'VariableNames', ...
        {'X','Y','Fx','Fy','GeoUx','GeoUy','RadUx','RadUy','Difference'});
end

function plot_response(g,R,scale,geo,rad)
% All panels use the noise-free recovered weights.
    figure(4); clf;
    set(gcf,'Name','Recovered models under new force - zero noise', ...
        'Color','w','NumberTitle','off','Units','normalized','OuterPosition',[0 0 1 1]);
    G=R.models(1); B=R.models(2); p=g.pts;
    wl=shared_limits([G.V;B.V]);
    [ul,bounds]=common_response_limits(g,R,scale,geo,rad);
    for j=1:2
        C=R.models(j);
        subplot(2,3,3*j-2); paint_scalar(g,p,C.V,wl); finish_disk_axis();
        title([C.name ': recovered V']);
        subplot(2,3,3*j-1); paint_scalar(g,p+scale*C.U,C.displacementNorm,ul);
        draw_reference_boundary(g); axis equal; axis(bounds); box on;
        xlabel('x'); ylabel('y'); title(sprintf('%s: new load',C.name));
    end
    subplot(2,3,[3 6]); paint_scalar(g,p,R.difference,shared_limits([0;R.difference]));
    finish_disk_axis(); title(sprintf('Pointwise difference; absolute D = %.3g',R.D));
end

function [ul,bounds]=common_response_limits(g,R,scale,geo,rad)
% Common color limits and axes for both training loads and the new load.
    if isempty(scale), scale=1; end
    G=R.models(1); B=R.models(2); p=g.pts;
    ul=shared_limits([0;geo.displacementNorm(:);rad.displacementNorm(:); ...
        G.originalNorm(:);B.originalNorm(:);G.displacementNorm;B.displacementNorm]);
    xy=[p;p+scale*G.U;p+scale*B.U];
    for s=1:geo.nExperiments
        xy=[xy;p+scale*geo.U(:,:,s);p+scale*rad.U(:,:,s); ...
            p+scale*G.Uoriginal(:,:,s);p+scale*B.Uoriginal(:,:,s)]; %#ok<AGROW>
    end
    lo=min(xy,[],1); hi=max(xy,[],1); pad=0.05*max(hi-lo);
    bounds=[lo(1)-pad hi(1)+pad lo(2)-pad hi(2)+pad];
end

function r = relative_percent(a,b)
% Relative error in percent; undefined when reference norm is zero.
    if b==0
        r=NaN;
    else
        r=100*a/b;
    end
end

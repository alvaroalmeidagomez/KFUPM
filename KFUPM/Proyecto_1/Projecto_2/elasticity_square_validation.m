function elasticity_square_validation(mode)
    % Compare 100 vertices with the requested count on the unit square.
    % Call elasticity_square_validation('replot') to reuse saved results.

    root = fullfile(pwd, 'square_validation_results_local_mesh_m30_m50');
    families = {'Hexagonal', 'Quadrilateral'};
    folders = {fullfile(root, 'hexagonal'), fullfile(root, 'quadrilateral')};
    redraw = nargin > 0;

    if redraw
        assert(strcmpi(mode, 'replot'), 'Use no argument or use ''replot''.');
        % Check both files before changing any figure.
        saved = cell(1, 2);
        for k = 1:2
            file = fullfile(folders{k}, 'results.mat');
            assert(exist(file, 'file') == 2, 'Missing results file. Run the experiment first.');
            saved{k} = load(file, 'Base', 'Requested');
        end
        requestedCount = saved{1}.Requested.N;
        for k = 1:2
            check_pair(saved{k}.Base, saved{k}.Requested, families{k}, requestedCount);
        end
        check_fields(saved{1}.Base, saved{2}.Base);
    else
        assert(exist('quadprog', 'file') ~= 0, ...
            'This experiment needs quadprog from Optimization Toolbox.');
        requestedCount = read_vertex_count();
        jitter = 0.10;  % Maximum movement as a fraction of the shortest local edge.
        oldState = rng;
        restoreState = onCleanup(@() rng(oldState)); %#ok<NASGU>
    end

    plotsSaved = false(1, 2);
    for k = 1:2
        shapeName = families{k};
        out = folders{k};
        if redraw
            Base = saved{k}.Base;
            Requested = saved{k}.Requested;
        else
            if ~exist(out, 'dir')
                mkdir(out);
            end
            Base = run_case(shapeName, 100, jitter);
            Requested = run_case(shapeName, requestedCount, jitter);
            check_pair(Base, Requested, shapeName, requestedCount);
            if k == 1
                firstBase = Base;
            else
                check_fields(firstBase, Base);
            end
            save(fullfile(out, 'results.mat'), 'Base', 'Requested');
            write_paired_tables(Base, Requested, out);
            fprintf('Saved data in %s\n', out);
        end
        plotsSaved(k) = plot_pair(Base, Requested, shapeName, out, 5 * (k - 1));
    end

    if all(plotsSaved)
        fprintf('Saved all ten figures in PNG and FIG format.\n');
    else
        warning(['Some figures could not be saved. An older figure may still be present. ' ...
            'See graphics_errors.txt in the affected folder.']);
    end
    fprintf('Results folder  %s\n', root);
end

function N = read_vertex_count()
    % Read plain text so MATLAB never evaluates an expression entered here.
    while true
        raw = strtrim(input('Enter the number of vertices for the larger mesh (> 100)  ', 's'));
        if ~isempty(regexp(raw, '^[0-9]+$', 'once'))
            N = str2double(raw);
            if isfinite(N) && N > 100 && N < flintmax && N == fix(N)
                return
            end
        end
        fprintf('Please enter a whole number greater than 100.\n');
    end
end

function check_pair(a, b, shapeName, requestedCount)
    % Reject results from different runs before comparing the meshes.
    assert(strcmp(a.shapeName, shapeName) && strcmp(b.shapeName, shapeName), ...
        'The mesh type does not match the results folder.');
    assert(a.N == 100 && b.N == requestedCount && b.N > 100 && ...
        size(a.P, 1) == a.N && size(b.P, 1) == b.N, ...
        'The vertex counts do not match. Run the four meshes again.');
    assert(a.jitter == b.jitter && isequal(a.sizes, [30 50]) && ...
        isequal(a.noise, [0 5 10]) && a.repeats == 3, ...
        'The saved settings do not match this experiment.');
    check_fields(a, b);
end

function check_fields(a, b)
    sameSettings = isequal(a.sizes, b.sizes) && isequal(a.noise, b.noise) && ...
        a.repeats == b.repeats && a.jitter == b.jitter;
    sameFields = isequal(a.coeff, b.coeff) && isequal(a.ex, b.ex) && ...
        isequal(a.train, b.train) && isequal(a.test, b.test);
    assert(sameSettings && sameFields, ...
        'All four meshes must use the same fields and experiment settings.');
end

function result = run_case(shapeName, Nrequested, jitter)
    % Each vertex has two displacement components. D is the bottom side.
    % J contains all other boundary vertices. Their length weights follow
    % the N area weights in every vector of unknowns.
    fprintf('\n%s mesh | N = %d\n', shapeName, Nrequested);
    [P, T, E, B, geoV, h, n, P0, cellAreas] = polygon_mesh(shapeName, Nrequested, jitter);
    N = size(P, 1);
    D = find(P(:, 2) == 0);
    boundary = unique(B(:));
    J = setdiff(boundary, D);
    nA = numel(J);
    L = N + nA;
    fixed = reshape([2 * D - 1, 2 * D]', [], 1);
    free = setdiff((1:2 * N)', fixed);
    assert(numel(D) >= 2 && nA > 0 && nA + numel(D) == numel(boundary), ...
        'The boundary vertices are not assigned correctly.');

    CellComplexInfo = cell_complex_information(P, T, E, B, D, J, free, ...
        cellAreas, h, jitter, Nrequested);
    for k = 1:height(CellComplexInfo)
        fprintf('%-42s %12.6g\n', CellComplexInfo.Quantity{k}, CellComplexInfo.Value(k));
    end
    [normal, lengths] = boundary_data(P, B, D, J);
    geoW = [geoV; lengths(J)];
    vertexIDs = (1:N)';
    GridReference = table(vertexIDs, P(:, 1), P(:, 2), ismember(vertexIDs, D), ...
        ismember(vertexIDs, J), geoV, lengths, 'VariableNames', ...
        {'VertexID', 'X', 'Y', 'Dirichlet', 'Neumann', ...
         'GeometricDomainArea', 'GeometricNeumannLength'});
    [K, dofs] = local_matrices(P, E);

    % Reset the field generator after building each mesh. This gives the
    % four meshes the same polynomial coefficients and test fields.
    rng(42, 'twister');

    % Each term contains y, so the displacement vanishes on the fixed side.
    [a, b] = ndgrid(0:3, 1:4);
    ex = [a(:), b(:)];
    ex = ex(sum(ex, 2) <= 5, :);
    nm = size(ex, 1);
    U = zeros(2 * N, 120);
    F = U;
    Tr = U;
    coeff = zeros(nm, 2, 120);
    % Draw each amplitude on a log scale between 0.001 and 1000.
    logAmplitudeRange = [-3, 3];
    amplitude = 10.^(logAmplitudeRange(1) + diff(logAmplitudeRange) * rand(120, 1));
    for s = 1:120
        A = amplitude(s) * randn(nm, 2);
        coeff(:, :, s) = A;
        [u, f, t] = manufactured(P, normal, ex, A);
        U(:, s) = reshape(u', [], 1);
        F(:, s) = reshape(f', [], 1);
        Tr(:, s) = reshape(t', [], 1);
    end
    order = randperm(120);
    train = order(1:50);
    test = order(101:end);
    sizes = [30, 50];
    noise = [0, 5, 10];
    repeats = 3;
    role = repmat({'Unused'}, 120, 1);
    role(test) = repmat({'Test'}, 20, 1);
    role(train) = repmat({'Training'}, 50, 1);
    peak = sqrt(sum(reshape(U.^2, 2, N, 120), 1));
    PolynomialMagnitudes = table((1:120)', role, amplitude, max(abs(reshape(coeff, [], 120)), ...
        [], 1)', max(reshape(peak, N, 120), [], 1)', sqrt(sum(U.^2, 1))', 'VariableNames', ...
        {'SolutionID', 'Role', 'AmplitudeFactor', 'MaxAbsCoefficient', 'MaxNodalMagnitude', ...
        'DisplacementL2'});
    disp(PolynomialMagnitudes);

    assert(all(all(U(fixed, :) == 0)), 'The bottom side must have zero displacement.');
    assert(all(sqrt(sum(U.^2, 1)) > 0), 'A test or training field is zero.');
    assert(isempty(intersect(train, test)) && numel(train) == max(sizes), ...
        'The training and test sets must be disjoint.');

    % Use the same 20 test loads for the two references and all fitted weights.
    model.N = N;
    model.J = J;
    model.fixed = fixed;
    model.free = free;
    model.dofs = dofs;
    model.K = K;
    model.bodyForce = F(:, test);
    model.traction = Tr(:, test);
    model.exact = U(:, test);

    % The first constraint fixes the area. The second fixes the Neumann length.
    H = zeros(2, L);
    H(1, 1:N) = 1;
    H(2, N + 1:end) = 1;
    target = [1; 3];
    w0 = [ones(N, 1) / N; 3 * ones(nA, 1) / nA];
    opts = optimoptions('quadprog', 'Algorithm', 'interior-point-convex', 'Display', 'off');

    [ReferencePrediction, ReferenceTestCases] = reference_predictions(w0, geoW, model, test);
    disp(ReferencePrediction);

    % Index results by training size, noise level and repeat.
    % Arrays of weights and test errors have one extra leading dimension.
    MAE = nan(numel(sizes), numel(noise), repeats);
    REL = MAE;
    RMS = MAE;
    residual = MAE;
    nullity = MAE;
    flags = MAE;
    forwardRank = MAE;
    forwardResidual = MAE;
    invCond = MAE;
    fwdCond = MAE;
    fwdRelResidual = MAE;
    minEig = MAE;
    weights = nan(L, numel(sizes), numel(noise), repeats);
    individual = nan(numel(test), numel(sizes), numel(noise), repeats);
    individualRel = individual;
    individualRMSE = individual;
    NoiseAuditData = [];
    ObjectiveData = [];
    GeoData = [];
    BaselineData = [];
    KKTData = [];

    % Each exact equilibrium matrix is the same for all three repeats.
    M0 = cell(max(sizes), 1);
    zeroLoad = zeros(2 * N, 1);
    for s = 1:max(sizes)
        k = train(s);
        M0{s} = equilibrium(U(:, k), F(:, k), Tr(:, k), K, dofs, J, free, N);
    end

    % Use the same noise direction for both training sizes and both positive
    % noise levels. Fixed components stay at zero.
    for r = 1:repeats
        Z = randn(2 * N, max(sizes));
        Z(fixed, :) = 0;
        M1 = cell(max(sizes), 1);
        for s = 1:max(sizes)
            Z(:, s) = Z(:, s) * norm(U(:, train(s))) / norm(Z(:, s));
            M1{s} = equilibrium(Z(:, s), zeroLoad, zeroLoad, K, dofs, J, free, N);
        end
        for p = 1:numel(noise)
            % Copy the single fit at 0% noise to fill the rectangular arrays.
            % Each table counts this fit only once per training size.
            if noise(p) == 0 && r > 1
                invCond(:, p, r) = invCond(:, p, 1);
                fwdCond(:, p, r) = fwdCond(:, p, 1);
                fwdRelResidual(:, p, r) = fwdRelResidual(:, p, 1);
                minEig(:, p, r) = minEig(:, p, 1);
                MAE(:, p, r) = MAE(:, p, 1);
                REL(:, p, r) = REL(:, p, 1);
                RMS(:, p, r) = RMS(:, p, 1);
                residual(:, p, r) = residual(:, p, 1);
                nullity(:, p, r) = nullity(:, p, 1);
                flags(:, p, r) = flags(:, p, 1);
                forwardRank(:, p, r) = forwardRank(:, p, 1);
                forwardResidual(:, p, r) = forwardResidual(:, p, 1);
                weights(:, :, p, r) = weights(:, :, p, 1);
                individual(:, :, p, r) = individual(:, :, p, 1);
                individualRel(:, :, p, r) = individualRel(:, :, p, 1);
                individualRMSE(:, :, p, r) = individualRMSE(:, :, p, 1);
                continue
            end

            % Add fields in order. Solve after the first 30 and all 50.
            Q = zeros(L);
            idx = 0;
            for s = 1:max(sizes)
                M = M0{s} + noise(p) / 100 * M1{s};
                Q = Q + full(M' * M);
                if ~ismember(s, sizes)
                    continue
                end
                idx = idx + 1;
                exactNorm = sqrt(sum(U(:, train(1:s)).^2, 1));
                perturbNorm = (noise(p) / 100) * sqrt(sum(Z(:, 1:s).^2, 1));
                actualPercent = 100 * perturbNorm ./ exactNorm;
                assert(all(isfinite(actualPercent)) && ...
                    max(abs(actualPercent - noise(p))) < 1e-9, ...
                    'The actual noise level differs from the requested level.');
                NoiseAuditData(end + 1, :) = [s, noise(p), r, min(actualPercent), ...
                    mean(actualPercent), max(actualPercent), sqrt(mean(perturbNorm.^2))];
                R = (Q + Q') / (2 * s);
                scale = max(norm(R, 'fro'), eps);

                [w, flag, checks] = solve_inverse(R, scale, H, target, w0, opts, s, noise(p), r);
                weights(:, idx, p, r) = w;
                flags(idx, p, r) = flag;
                KKTData(end + 1, :) = checks;

                % Report the residual in the original units. The eigenvalues
                % describe the scaled matrix with the two sum constraints.
                residual(idx, p, r) = sqrt(max(0, w' * R * w));
                ev = eig(R / scale + H' * H);
                active = ev > 1e-10 * max(ev);
                nullity(idx, p, r) = sum(~active);
                invCond(idx, p, r) = max(ev) / min(ev(active));
                recoveredRMS = residual(idx, p, r);
                uniformRMS = sqrt(max(0, w0' * R * w0));
                ObjectiveData(end + 1, :) = [s, noise(p), r, recoveredRMS, uniformRMS, ...
                    100 * recoveredRMS / max(uniformRMS, realmin)];
                if w' * R * w > w0' * R * w0 + 1e-8 * scale
                    warning('Uniform weights gave a lower training error.');
                end
                for weightType = 1:2
                    if weightType == 1
                        ix = 1:N;
                    else
                        ix = N + 1:L;
                    end
                    delta = w(ix) - geoW(ix);
                    GeoData(end + 1, :) = [s, noise(p), r, weightType, ...
                        norm(delta, 1) / norm(geoW(ix), 1) * 100, ...
                        norm(delta) / norm(geoW(ix)) * 100, mean(abs(delta)), max(abs(delta))];
                end

                % Solve for all test loads and store the errors for each one.
                data = solve_forward(w, model);
                if data.nullity > 0
                    warning(['The forward matrix is rank deficient for m = %d, noise = %g%%, ' ...
                        'repeat = %d. Using the minimum-norm solution.'], s, noise(p), r);
                end
                forwardRank(idx, p, r) = data.rank;
                minEig(idx, p, r) = data.minimum;
                fwdCond(idx, p, r) = data.condition;
                forwardResidual(idx, p, r) = data.residual;
                fwdRelResidual(idx, p, r) = data.relativeResidual;
                individual(:, idx, p, r) = data.testMAE;
                individualRMSE(:, idx, p, r) = data.testRMSE;
                individualRel(:, idx, p, r) = data.testRelative;
                MAE(idx, p, r) = data.mae;
                RMS(idx, p, r) = data.rmse;
                REL(idx, p, r) = mean(data.testRelative);
                BaselineData(end + 1, :) = [s, noise(p), r, data.rank, data.nullity, ...
                    data.fixedError];
                fprintf('Repeat %d | m = %d | noise = %g%% | MAE = %.4e\n', ...
                    r, s, noise(p), MAE(idx, p, r));
            end
        end
    end
    assert(all(isfinite(weights(:))) && all(isfinite(individualRel(:))), ...
        'Nonfinite numerical results.');

    % Save the mesh, fields, fitted weights, and test errors.
    result.shapeName = shapeName;
    result.N = N;
    result.Nrequested = Nrequested;
    result.n = n;
    result.h = h;
    result.P0 = P0;
    result.P = P;
    result.T = T;
    result.E = E;
    result.B = B;
    result.D = D;
    result.J = J;
    result.jitter = jitter;
    result.cellAreas = cellAreas;
    result.CellComplexInfo = CellComplexInfo;
    result.GridReference = GridReference;
    result.geoW = geoW;
    result.w0 = w0;
    result.U = U;
    result.F = F;
    result.Tr = Tr;
    result.ex = ex;
    result.coeff = coeff;
    result.amplitude = amplitude;
    result.logAmplitudeRange = logAmplitudeRange;
    result.PolynomialMagnitudes = PolynomialMagnitudes;
    result.train = train;
    result.test = test;
    result.sizes = sizes;
    result.noise = noise;
    result.repeats = repeats;
    result.weights = weights;
    result.MAE = MAE;
    result.RMS = RMS;
    result.REL = REL;
    result.individual = individual;
    result.individualRMSE = individualRMSE;
    result.individualRel = individualRel;
    result.residual = residual;
    result.nullity = nullity;
    result.flags = flags;
    result.forwardRank = forwardRank;
    result.forwardResidual = forwardResidual;
    result.minEig = minEig;
    result.invCond = invCond;
    result.fwdCond = fwdCond;
    result.fwdRelResidual = fwdRelResidual;
    result.ReferencePrediction = ReferencePrediction;
    result.ReferenceTestCases = ReferenceTestCases;

    result = prediction_tables(result);
    result = weight_tables(result);
    result = vertex_tables(result);
    result = solver_tables(result, NoiseAuditData, ObjectiveData, GeoData, BaselineData, KKTData);
    result = comparison_tables(result, numel(free));
    check_results(result);
end

function result = prediction_tables(result)
    U = result.U;
    coeff = result.coeff;
    sizes = result.sizes;
    train = result.train;
    test = result.test;
    noise = result.noise;
    repeats = result.repeats;
    MAE = result.MAE;
    REL = result.REL;
    RMS = result.RMS;
    residual = result.residual;
    nullity = result.nullity;
    forwardRank = result.forwardRank;
    forwardResidual = result.forwardResidual;
    individual = result.individual;
    individualRMSE = result.individualRMSE;
    individualRel = result.individualRel;

    nm = size(result.ex, 1);

    % Check field rank and the share of energy in the largest fields.
    trainingRows = zeros(numel(sizes), 8);
    for sizeID = 1:numel(sizes)
        mm = sizes(sizeID);
        idsTrain = train(1:mm);
        X = U(:, idsTrain);
        energy = sum(X.^2, 1);
        sorted = sort(energy, 'descend');
        coefficientMatrix = reshape(coeff(:, :, idsTrain), 2 * nm, mm);
        topShare = sum(sorted(1:ceil(0.1 * mm))) / sum(energy) * 100;
        effectiveSize = sum(energy)^2 / sum(energy.^2);
        trainingRows(sizeID, :) = [mm, 2 * nm, rank(coefficientMatrix), rank(X), ...
            min(sqrt(energy)), max(sqrt(energy)), topShare, effectiveSize];
    end
    TrainingInformation = array2table(trainingRows, 'VariableNames', {'TrainingSize', ...
        'PolynomialSpaceDimension', 'CoefficientRank', 'DisplacementRank', 'MinDisplacementL2', ...
        'MaxDisplacementL2', 'Top10PercentEnergySharePercent', 'EnergyEffectiveSampleSize'});
    disp(TrainingInformation);

    % Compare test errors at m = 30 and m = 50 using the same noise.
    changeRows = [];
    for noiseID = 1:numel(noise)
        nr = repeats;
        if noise(noiseID) == 0
            nr = 1;
        end
        for repeatIndex = 1:nr
            e1 = individualRel(:, 1, noiseID, repeatIndex);
            e2 = individualRel(:, 2, noiseID, repeatIndex);
            d = e2 - e1;
            changeRows(end + 1, :) = [noise(noiseID), repeatIndex, mean(e1), mean(e2), mean(d), ...
                median(d), sum(d < 0), sum(d > 0), sum(d == 0)];
        end
    end
    PairedPrediction = array2table(changeRows, 'VariableNames', {'NoisePercent', 'Repeat', ...
        'MeanRelativeM30', 'MeanRelativeM50', 'MeanChangePercentagePoints', ...
        'MedianChangePercentagePoints', 'ImprovedTests', 'WorsenedTests', 'UnchangedTests'});
    disp(PairedPrediction);

    % One row per training size and noise level.
    [trainingGrid, noiseGrid] = ndgrid(sizes, noise);
    avg = mean(MAE, 3);
    sd = std(MAE, 0, 3);
    rel = mean(REL, 3);
    rm = mean(RMS, 3);
    rr = mean(residual, 3);
    nr = mean(nullity, 3);
    fr = min(forwardRank, [], 3);
    fres = mean(forwardResidual, 3);

    relativeSD = std(REL, 0, 3);
    rmseSD = std(RMS, 0, 3);
    Summary = table(trainingGrid(:), noiseGrid(:), avg(:), sd(:), rel(:), relativeSD(:), ...
        rm(:), rmseSD(:), rr(:), nr(:), fr(:), fres(:), 'VariableNames', ...
        {'TrainingSize', 'NoisePercent', 'TestMAE', 'TestMAE_SD', ...
         'MeanRelativeL2Percent', 'MeanRelativeL2_SD', 'TestRMSE', 'TestRMSE_SD', ...
         'TrainingResidualRMS', 'MeanNumericalNullity', 'MinForwardRank', 'ForwardResidualMean'});
    disp(Summary);
    TestCases = array2table([test(:), individual(:, :, 1, 1)], ...
        'VariableNames', {'SolutionID', 'MAE_m30', 'MAE_m50'});
    disp(TestCases);

    % Save the errors for each test and count the 0% noise case once.
    [si, mi, noiseIndex, ri] = ndgrid(1:numel(test), 1:numel(sizes), 1:numel(noise), 1:repeats);
    TestAll = table(reshape(test(si(:)), [], 1), reshape(sizes(mi(:)), [], 1), ...
        reshape(noise(noiseIndex(:)), [], 1), ri(:), individual(:), ...
        individualRMSE(:), individualRel(:), ...
        'VariableNames', {'SolutionID', 'TrainingSize', 'NoisePercent', 'Repeat', 'MAE', ...
            'RMSE', 'RelativeL2Percent'});
    TestAll = TestAll(TestAll.NoisePercent ~= 0 | TestAll.Repeat == 1, :);

    TestCasesRelative = array2table([test(:), individualRel(:, :, 1, 1)], ...
        'VariableNames', {'SolutionID', 'REL_m30', 'REL_m50'});

    result.TestAll = TestAll;
    result.TestCasesRelative = TestCasesRelative;
    result.Summary = Summary;
    result.TestCases = TestCases;
    result.TrainingInformation = TrainingInformation;
    result.PairedPrediction = PairedPrediction;
end

function result = weight_tables(result)
    N = result.N;
    P = result.P;
    J = result.J;
    sizes = result.sizes;
    noise = result.noise;
    repeats = result.repeats;
    weights = result.weights;
    w0 = result.w0;

    nA = numel(J);
    L = N + nA;
    W = weights(:, :, 1, 1);
    [trainingGrid, noiseGrid] = ndgrid(sizes, noise);
    boundaryWeights = expand_boundary_weights(W(N + 1:end, :), J, N);
    NoiseFreeWeights = array2table([P, W(1:N, :), boundaryWeights], ...
        'VariableNames', {'X', 'Y', 'V30', 'V50', 'A30', 'A50'});

    % Compare the fitted weights with the uniform weights.
    % Average over vertices first and over noise repeats second.
    DV = bsxfun(@minus, weights(1:N, :, :, :), 1 / N);
    DA = bsxfun(@minus, weights(N + 1:end, :, :, :), 3 / nA);
    MSEV = reshape(mean(DV.^2, 1), 2, numel(noise), repeats);
    MSEA = reshape(mean(DA.^2, 1), 2, numel(noise), repeats);
    MAPEV = reshape(100 .* mean(abs(DV), 1) .* N, 2, numel(noise), repeats);
    MAPEA = reshape(100 .* mean(abs(DA), 1) .* (nA / 3), 2, numel(noise), repeats);
    meanRV = mean(MAPEV, 3);
    meanRA = mean(MAPEA, 3);
    sdRV = std(MAPEV, 0, 3);
    sdRA = std(MAPEA, 0, 3);
    RelativeWeightErrors = table(trainingGrid(:), noiseGrid(:), meanRV(:), meanRA(:), sdRV(:), ...
        sdRA(:), ...
        'VariableNames', {'TrainingSize', 'NoisePercent', 'DomainMeanRelativePercent', ...
            'BoundaryMeanRelativePercent', 'DomainRelativeSD', 'BoundaryRelativeSD'});
    disp(RelativeWeightErrors);

    % Check Figure 4 against the relative deviations at each vertex.
    relativeRows = [];
    for noiseID = 1:numel(noise)
        repeatCount = repeats;
        if noise(noiseID) == 0
            repeatCount = 1;
        end
        for sizeID = 1:numel(sizes)
            for repeatIndex = 1:repeatCount
                for weightType = 1:2
                    if weightType == 1
                        ix = 1:N;
                        expected = MAPEV(sizeID, noiseID, repeatIndex);
                    else
                        ix = N + 1:L;
                        expected = MAPEA(sizeID, noiseID, repeatIndex);
                    end
                    d = 100 * abs(weights(ix, sizeID, noiseID, repeatIndex) - w0(ix)) ./ w0(ix);
                    assert(abs(mean(d) - expected) < 1e-9 * max(1, expected), ...
                        'Relative metric mismatch.');
                    relativeRows(end + 1, :) = [sizes(sizeID), noise(noiseID), repeatIndex, ...
                        weightType, mean(d), median(d), std(d, 1), max(d), sqrt(mean(d.^2)), ...
                        100 * mean(d > 100)];
                end
            end
        end
    end
    RelativeByRepeat = array2table(relativeRows, 'VariableNames', {'TrainingSize', ...
        'NoisePercent', 'Repeat', 'WeightType', 'MeanRelativePercent', 'MedianRelativePercent', ...
        'SpatialSDPercent', 'MaxRelativePercent', 'RMSRelativePercent', 'VerticesAbove100Percent'});
    relativeLabels = {'DomainArea'; 'NeumannLength'};
    RelativeByRepeat.WeightType = relativeLabels(RelativeByRepeat.WeightType);
    assert(height(RelativeByRepeat) == 28 && height(RelativeWeightErrors) == 6, ...
        'Incorrect relative table dimensions.');

    % A negative change from m = 30 to m = 50 means the weights are closer to uniform.
    relativeRows = [];
    for noiseID = 1:numel(noise)
        repeatCount = repeats;
        if noise(noiseID) == 0
            repeatCount = 1;
        end
        for repeatIndex = 1:repeatCount
            domain = MAPEV(:, noiseID, repeatIndex);
            boundary = MAPEA(:, noiseID, repeatIndex);
            relativeRows(end + 1, :) = [noise(noiseID), repeatIndex, ...
                domain(1), domain(2), domain(2) - domain(1), ...
                boundary(1), boundary(2), boundary(2) - boundary(1)];
        end
    end
    RelativePaired = array2table(relativeRows, 'VariableNames', {'NoisePercent', 'Repeat', ...
        'DomainM30Percent', 'DomainM50Percent', 'DomainChangePP', 'BoundaryM30Percent', ...
        'BoundaryM50Percent', 'BoundaryChangePP'});
    assert(height(RelativePaired) == 7, 'Incorrect paired row count.');

    disp(RelativeByRepeat);
    disp(RelativePaired);

    meanV = mean(MSEV, 3);
    meanA = mean(MSEA, 3);
    sdV = std(MSEV, 0, 3);
    sdA = std(MSEA, 0, 3);
    WeightErrors = table(trainingGrid(:), noiseGrid(:), meanV(:), meanA(:), sdV(:), sdA(:), ...
        'VariableNames', {'TrainingSize', 'NoisePercent', 'VolumeMSE', 'BoundaryMSE', ...
            'VolumeMSE_SD', 'BoundaryMSE_SD'});
    disp(WeightErrors);
    UniformWeights = table(P(:, 1), P(:, 2), ones(N, 1) / N, ...
        expand_boundary_weights(3 * ones(nA, 1) / nA, J, N), 'VariableNames', {'X', 'Y', ...
        'UniformV', 'UniformA'});

    % Summarize each fit, then average over the repeats.
    VolumeStatisticsByRepeat = weight_statistics(weights(1:N, :, :, :), sizes, noise, repeats, ...
        1 / N);
    AreaStatisticsByRepeat = weight_statistics(weights(N + 1:end, :, :, :), sizes, noise, ...
        repeats, 3 / nA);
    VolumeStatistics = summarize_weight_statistics(VolumeStatisticsByRepeat, sizes, noise);
    AreaStatistics = summarize_weight_statistics(AreaStatisticsByRepeat, sizes, noise);
    disp(VolumeStatistics);
    disp(AreaStatistics);
    result.NoiseFreeWeights = NoiseFreeWeights;
    result.WeightErrors = WeightErrors;
    result.UniformWeights = UniformWeights;
    result.MSEV = MSEV;
    result.MSEA = MSEA;
    result.MAPEV = MAPEV;
    result.MAPEA = MAPEA;
    result.RelativeWeightErrors = RelativeWeightErrors;
    result.RelativeByRepeat = RelativeByRepeat;
    result.RelativePaired = RelativePaired;
    result.VolumeStatistics = VolumeStatistics;
    result.AreaStatistics = AreaStatistics;
    result.VolumeStatisticsByRepeat = VolumeStatisticsByRepeat;
    result.AreaStatisticsByRepeat = AreaStatisticsByRepeat;
end

function result = vertex_tables(result)
    N = result.N;
    P = result.P;
    J = result.J;
    sizes = result.sizes;
    noise = result.noise;
    repeats = result.repeats;
    weights = result.weights;
    w0 = result.w0;

    nA = numel(J);
    L = N + nA;

    % Compute the variance between training sizes for each repeat.
    % Then average the variances over the repeats.
    VarByRepeat = reshape(var(weights, 1, 2), L, numel(noise), repeats);
    VarM = mean(VarByRepeat, 3);
    VarRelative = bsxfun(@rdivide, VarM, w0.^2); % Ratio to the squared uniform weight.
    [vi, ni] = ndgrid(1:L, 1:numel(noise));
    ids = [(1:N)'; J(:)];
    kind = [repmat({'Volume'}, N, 1); repmat({'Area'}, nA, 1)];
    vertex = ids(vi(:));
    xyz = P(vertex, :);
    VarianceTable = table(vertex, kind(vi(:)), xyz(:, 1), xyz(:, 2), ...
        reshape(noise(ni(:)), [], 1), VarM(:), VarRelative(:), ...
        'VariableNames', {'VertexID', 'WeightType', 'X', 'Y', 'NoisePercent', ...
            'VarianceAcrossM', 'NormalizedVarianceAcrossM'});

    % Compare each weight with its uniform reference.
    [wi, mi, noiseIndex, ri] = ndgrid(1:L, 1:numel(sizes), 1:numel(noise), 1:repeats);
    ref = w0(wi(:));
    vertex = ids(wi(:));
    AllWeights = table(vertex, kind(wi(:)), reshape(sizes(mi(:)), [], 1), ...
        reshape(noise(noiseIndex(:)), [], 1), ri(:), weights(:), ref, abs(weights(:) - ref), ...
        100 * abs(weights(:) - ref) ./ ref, ...
        'VariableNames', {'VertexID', 'WeightType', 'TrainingSize', 'NoisePercent', 'Repeat', ...
            'RecoveredWeight', 'UniformReference', 'AbsoluteDeviation', ...
            'RelativeDeviationPercent'});
    AllWeights = AllWeights(AllWeights.NoisePercent ~= 0 | AllWeights.Repeat == 1, :);

    % Compute the mean and variance at each vertex with no measurement noise.
    % Each column of W contains the weights from one fit.
    W = weights(:, :, 1, 1);
    ends = 2:numel(sizes);
    ng = numel(ends);
    CumMean = zeros(L, ng);
    CumVar = CumMean;
    for g = 1:ng
        CumMean(:, g) = mean(W(:, 1:ends(g)), 2);
        CumVar(:, g) = var(W(:, 1:ends(g)), 1, 2); % population variance
    end
    CumSD = sqrt(CumVar);
    CumNormalizedVar = bsxfun(@rdivide, CumVar, w0.^2);
    [wi, gi] = ndgrid(1:L, 1:ng);
    vertex = ids(wi(:));
    xyz = P(vertex, :);
    GroupLabels = arrayfun(@(k) sprintf('%d ', sizes(1:k)), ends, 'UniformOutput', false);
    GroupLabels = cellfun(@strtrim, GroupLabels, 'UniformOutput', false);
    CumulativeStats = table(vertex, kind(wi(:)), xyz(:, 1), xyz(:, 2), ...
        reshape(GroupLabels(gi(:)), [], 1), reshape(ends(gi(:)), [], 1), ...
        reshape(sizes(ends(gi(:))), [], 1), CumMean(:), CumVar(:), ...
        CumSD(:), CumNormalizedVar(:), ...
        'VariableNames', {'VertexID', 'WeightType', 'X', 'Y', 'TrainingSizes', ...
            'NumReconstructions', 'MaxTrainingSize', 'MeanWeight', 'PopulationVariance', ...
            'StandardDeviation', 'NormalizedVariance'});

    % Summarize area and length weights separately.
    cs = zeros(2 * ng, 8);
    types = cell(2 * ng, 1);
    groups = types;
    for g = 1:ng
        for t = 1:2
            if t == 1
                ix = 1:N;
                types{2 * g - 2 + t} = 'Volume';
            else
                ix = N + 1:L;
                types{2 * g - 2 + t} = 'Area';
            end
            k = 2 * g - 2 + t;
            groups{k} = GroupLabels{g};
            v = CumVar(ix, g);
            a = CumMean(ix, g);
            cs(k, :) = [ends(g), sizes(ends(g)), sum(a), mean(a), mean(v), max(v), ...
                sqrt(mean(v)), mean(CumNormalizedVar(ix, g))];
        end
    end
    groupTable = table(groups, types, 'VariableNames', {'TrainingSizes', 'WeightType'});
    values = array2table(cs, 'VariableNames', {'NumReconstructions', 'MaxTrainingSize', ...
        'SumMeanWeights', 'SpatialMeanWeight', 'SpatialMeanVariance', 'MaxVertexVariance', ...
        'RMSVertexSD', 'SpatialMeanNormalizedVariance'});
    CumulativeSummary = [groupTable, values];
    disp(CumulativeSummary);

    % Compare the two training sizes without displacement noise.
    % With only 30 and 50 fields, the second fit is the final fit.
    % Its distance to the final fit is therefore zero.
    ChangeData = zeros(2 * ng, 9);
    ChangeType = cell(2 * ng, 1);
    for g = 1:ng
        for t = 1:2
            if t == 1
                ix = 1:N;
                ChangeType{2 * g - 2 + t} = 'Volume';
            else
                ix = N + 1:L;
                ChangeType{2 * g - 2 + t} = 'Area';
            end
            k = 2 * g - 2 + t;
            prev = W(ix, g);
            next = W(ix, g + 1);
            delta = next - prev;
            ChangeData(k, :) = [sizes(g), sizes(g + 1), norm(delta), ...
                100 * norm(delta) / norm(prev), mean(abs(delta)), max(abs(delta)), ...
                norm(next - W(ix, end)), 100 * norm(next - W(ix, end)) / norm(W(ix, end)), ...
                100 * norm(CumMean(ix, g) - w0(ix)) / norm(w0(ix))];
        end
    end
    ConsecutiveChanges = [table(ChangeType, 'VariableNames', {'WeightType'}), ...
        array2table(ChangeData, 'VariableNames', {'PreviousM', 'CurrentM', 'AbsoluteL2Change', ...
        'RelativeL2ChangePercent', 'MeanAbsoluteChange', 'MaxAbsoluteChange', ...
        'L2DistanceToM50', 'RelativeDistanceToM50Percent', ...
        'CumulativeMeanDeviationFromUniformPercent'})];
    disp(ConsecutiveChanges);

    % Find the vertex with the largest variance in each group.
    NoiseFreeVolumeStatistics = CumulativeStats(strcmp(CumulativeStats.WeightType, 'Volume'), :);
    NoiseFreeAreaStatistics = CumulativeStats(strcmp(CumulativeStats.WeightType, 'Area'), :);
    PeakVertex = zeros(2 * ng, 1);
    PeakVariance = PeakVertex;
    for g = 1:ng
        for t = 1:2
            if t == 1
                ix = 1:N;
            else
                ix = N + 1:L;
            end
            k = 2 * g - 2 + t;
            [PeakVariance(k), j] = max(CumVar(ix, g));
            PeakVertex(k) = ids(ix(j));
        end
    end
    PeakStatistics = [CumulativeSummary(:, {'TrainingSizes', 'WeightType'}), ...
        table(PeakVertex, PeakVariance)];

    result.VarByRepeat = VarByRepeat;
    result.VarM = VarM;
    result.VarRelative = VarRelative;
    result.VarianceTable = VarianceTable;
    result.AllWeights = AllWeights;
    result.CumMean = CumMean;
    result.CumVar = CumVar;
    result.CumSD = CumSD;
    result.CumNormalizedVar = CumNormalizedVar;
    result.CumulativeStats = CumulativeStats;
    result.CumulativeSummary = CumulativeSummary;
    result.GroupLabels = GroupLabels;
    result.ends = ends;
    result.ConsecutiveChanges = ConsecutiveChanges;
    result.PeakStatistics = PeakStatistics;
    result.NoiseFreeVolumeStatistics = NoiseFreeVolumeStatistics;
    result.NoiseFreeAreaStatistics = NoiseFreeAreaStatistics;
end

function result = solver_tables(result, ...
        NoiseAuditData, ObjectiveData, GeoData, BaselineData, KKTData)
    N = result.N;
    weights = result.weights;
    w0 = result.w0;
    sizes = result.sizes;
    noise = result.noise;
    repeats = result.repeats;

    L = numel(w0);
    [SolverDiagnostics, PredictionDistribution, NoiseSensitivity, ...
        TrainingSizeSensitivity, DiagnosticSummary] = extra_diagnostics(result);

    disp(DiagnosticSummary);

    % Check the noise level, objective and deviations from uniform weights.
    NoiseAudit = array2table(NoiseAuditData, 'VariableNames', {'TrainingSize', 'NoisePercent', ...
        'Repeat', 'MinActualPercent', 'MeanActualPercent', 'MaxActualPercent', ...
        'AbsolutePerturbationRMS'});
    ObjectiveComparison = array2table(ObjectiveData, 'VariableNames', {'TrainingSize', ...
        'NoisePercent', 'Repeat', 'RecoveredResidualRMS', 'UniformResidualRMS', ...
        'RecoveredToUniformPercent'});
    A = [];
    for j = 1:numel(noise)
        nr = repeats;
        if noise(j) == 0
            nr = 1;
        end
        for i = 1:numel(sizes)
            for r = 1:nr
                for t = 1:2
                    if t == 1
                        ix = 1:N;
                    else
                        ix = N + 1:L;
                    end
                    w = weights(ix, i, j, r);
                    ref = w0(ix);
                    d = w - ref;
                    A(end + 1, :) = [sizes(i), noise(j), r, t, norm(d, 1) / norm(ref, 1) * 100, ...
                        norm(d) / norm(ref) * 100, mean(abs(d)), sum(w <= 1e-8 * max(ref))];
                end
            end
        end
    end
    UniformDeviation = array2table(A, 'VariableNames', {'TrainingSize', 'NoisePercent', ...
        'Repeat', 'WeightType', 'RelativeL1Percent', 'RelativeL2Percent', ...
        'MeanAbsoluteDeviation', 'NearZeroWeights'});
    labels = {'DomainArea'; 'NeumannLength'};
    UniformDeviation.WeightType = labels(UniformDeviation.WeightType);

    assert(height(NoiseAudit) == 14 && height(ObjectiveComparison) == 14 && ...
        height(UniformDeviation) == 28, 'A weight or noise check is missing.');
    disp(NoiseAudit);
    disp(ObjectiveComparison);
    disp(UniformDeviation);
    GeometricDeviation = array2table(GeoData, 'VariableNames', {'TrainingSize', 'NoisePercent', ...
        'Repeat', 'WeightType', 'RelativeL1Percent', 'RelativeL2Percent', ...
        'MeanAbsoluteDeviation', 'MaxAbsoluteDeviation'});
    GeometricDeviation.WeightType = labels(GeometricDeviation.WeightType);
    ForwardAudit = array2table(BaselineData, 'VariableNames', {'TrainingSize', 'NoisePercent', ...
        'Repeat', 'ForwardRank', 'ForwardNullity', 'MaxDirichletViolation'});
    assert(height(GeometricDeviation) == 28 && height(ForwardAudit) == 14, ...
        'A geometry or forward check is missing.');
    assert(all(ForwardAudit.MaxDirichletViolation == 0), 'Dirichlet violation.');

    disp(GeometricDeviation);
    disp(ForwardAudit);
    KKTDiagnostics = array2table(KKTData, 'VariableNames', {'TrainingSize', 'NoisePercent', ...
        'Repeat', 'StationarityInf', 'ScaledStationarityInf', 'ComplementarityInf', ...
        'DualViolation', 'EqualityViolation', 'LowerBoundViolation'});
    assert(height(KKTDiagnostics) == 14, 'Incorrect KKT row count.');
    disp(KKTDiagnostics);
    result.SolverDiagnostics = SolverDiagnostics;
    result.PredictionDistribution = PredictionDistribution;
    result.NoiseSensitivity = NoiseSensitivity;
    result.TrainingSizeSensitivity = TrainingSizeSensitivity;
    result.DiagnosticSummary = DiagnosticSummary;
    result.NoiseAudit = NoiseAudit;
    result.ObjectiveComparison = ObjectiveComparison;
    result.UniformDeviation = UniformDeviation;
    result.GeometricDeviation = GeometricDeviation;
    result.ForwardAudit = ForwardAudit;
    result.KKTDiagnostics = KKTDiagnostics;
end

function result = comparison_tables(result, numberFree)
    N = result.N;
    weights = result.weights;
    w0 = result.w0;
    geoW = result.geoW;
    sizes = result.sizes;
    noise = result.noise;
    repeats = result.repeats;
    individualRel = result.individualRel;
    ReferenceTestCases = result.ReferenceTestCases;
    ReferencePrediction = result.ReferencePrediction;
    Summary = result.Summary;
    fwdRelResidual = result.fwdRelResidual;

    L = numel(w0);
    meanV = mean(result.MSEV, 3);
    meanA = mean(result.MSEA, 3);
    meanRV = mean(result.MAPEV, 3);
    meanRA = mean(result.MAPEA, 3);
    fr = min(result.forwardRank, [], 3);

    % Compare the two references and the fitted model on the same test fields.
    A = [];
    for j = 1:numel(noise)
        repeatCount = repeats;
        if noise(j) == 0
            repeatCount = 1;
        end
        for i = 1:numel(sizes)
            for r = 1:repeatCount
                e = individualRel(:, i, j, r);
                for b = 1:2
                    ref = ReferenceTestCases.RelativeL2Percent(ReferenceTestCases.ReferenceID == b);
                    delta = e - ref;
                    A(end + 1, :) = [sizes(i), noise(j), r, b, mean(e), mean(ref), mean(delta), ...
                        median(delta), sum(delta < 0), sum(delta > 0), sum(delta == 0)];
                end
            end
        end
    end
    ReferenceComparison = array2table(A, 'VariableNames', {'TrainingSize', 'NoisePercent', ...
        'Repeat', 'ReferenceID', 'RecoveredMeanRelativePercent', ...
        'ReferenceMeanRelativePercent', 'MeanChangePP', 'MedianChangePP', 'ImprovedTests', ...
        'WorsenedTests', 'UnchangedTests'});
    assert(height(ReferenceComparison) == 28 && height(ReferenceTestCases) == 40, ...
        'Incorrect reference comparison size.');

    disp(ReferenceComparison);

    % Collect the main results in one table.
    ScientificSummary = Summary(:, {'TrainingSize', 'NoisePercent', 'TestMAE', 'TestMAE_SD', ...
        'MeanRelativeL2Percent', 'MeanRelativeL2_SD', 'TestRMSE', 'TrainingResidualRMS'});
    ScientificSummary.DomainAreaMSE = meanV(:);
    ScientificSummary.NeumannLengthMSE = meanA(:);
    ScientificSummary.DomainAreaMeanRelativePercent = meanRV(:);
    ScientificSummary.NeumannLengthMeanRelativePercent = meanRA(:);
    ScientificSummary.ForwardMeanRelativeResidualPercent = reshape(mean(fwdRelResidual, 3), [], 1);
    ScientificSummary.MinForwardRank = fr(:);
    ScientificSummary.MaxForwardNullity = numberFree - fr(:);
    referenceErrors = ReferencePrediction.MeanRelativeL2Percent;
    rowCount = height(ScientificSummary);
    ScientificSummary.UniformTestRelativePercent = repmat(referenceErrors(1), rowCount, 1);
    ScientificSummary.GeometricTestRelativePercent = repmat(referenceErrors(2), rowCount, 1);
    errors = ScientificSummary.MeanRelativeL2Percent;
    ScientificSummary.ChangeVsUniformPP = errors - referenceErrors(1);
    ScientificSummary.ChangeVsGeometricPP = errors - referenceErrors(2);
    assert(height(ScientificSummary) == 6, 'Incorrect scientific summary size.');
    disp(ScientificSummary);

    % Normalize the weights before comparing their distributions.
    A = [];
    for noiseID = 1:numel(noise)
        repeatCount = repeats;
        if noise(noiseID) == 0
            repeatCount = 1;
        end
        for sizeID = 1:numel(sizes)
            for repeatIndex = 1:repeatCount
                for weightType = 1:2
                    if weightType == 1
                        ix = 1:N;
                    else
                        ix = N + 1:L;
                    end
                    v = max(weights(ix, sizeID, noiseID, repeatIndex), 0);
                    v = v / sum(v);
                    for referenceID = 1:2
                        if referenceID == 1
                            ref = w0(ix);
                        else
                            ref = geoW(ix);
                        end
                        ref = ref / sum(ref);
                        A(end + 1, :) = [sizes(sizeID), noise(noiseID), repeatIndex, ...
                            weightType, referenceID, .5 * sum(abs(v - ref)), ...
                            sqrt(sum((sqrt(v) - sqrt(ref)).^2) / 2), 1 / sum(v.^2)];
                    end
                end
            end
        end
    end
    DistributionDistances = array2table(A, 'VariableNames', {'TrainingSize', 'NoisePercent', ...
        'Repeat', 'WeightType', 'ReferenceID', 'TotalVariation', 'Hellinger', ...
        'EffectiveVertexCount'});
    weightLabels = {'DomainArea'; 'NeumannLength'};
    DistributionDistances.WeightType = weightLabels(DistributionDistances.WeightType);
    assert(height(DistributionDistances) == 56 && ...
        all(DistributionDistances.TotalVariation <= 1 + 1e-12), ...
        'The distance between weight distributions is invalid.');

    result.ReferenceComparison = ReferenceComparison;
    result.ScientificSummary = ScientificSummary;
    result.DistributionDistances = DistributionDistances;
end

function check_results(result)
    % Check every fit before the tables and figures are saved.
    N = result.N;
    weights = result.weights;
    domainSums = sum(weights(1:N, :, :, :), 1);
    edgeSums = sum(weights(N + 1:end, :, :, :), 1);
    assert(max(abs(domainSums(:) - 1)) < 1e-6 && max(abs(edgeSums(:) - 3)) < 1e-6, ...
        'The weight sums are incorrect.');
    assert(all(result.flags(:) > 0) && all(isfinite(result.MAE(:))) && ...
        all(isfinite(result.RMS(:))) && all(isfinite(result.REL(:))), ...
        'A fit failed or returned an invalid test error.');
    fits = numel(result.sizes) * (1 + (numel(result.noise) - 1) * result.repeats);
    assert(height(result.SolverDiagnostics) == fits && ...
        height(result.TestAll) == fits * numel(result.test) && ...
        height(result.AllWeights) == fits * numel(result.w0), ...
        'The saved tables have missing or repeated rows.');
end

function write_paired_tables(Base, Requested, out)
    % Each CSV starts with the 100-vertex mesh. Column N identifies each block.
    files = { ...
           'cell_complex_information.csv', 'CellComplexInfo'; ...
           'grid_geometric_reference.csv', 'GridReference'; ...
           'polynomial_magnitudes.csv', 'PolynomialMagnitudes'; ...
           'reference_prediction.csv', 'ReferencePrediction'; ...
           'reference_test_cases.csv', 'ReferenceTestCases'; ...
           'training_information.csv', 'TrainingInformation'; ...
           'paired_prediction.csv', 'PairedPrediction'; ...
           'noise_free_test_cases.csv', 'TestCases'; ...
           'noise_free_weights.csv', 'NoiseFreeWeights'; ...
           'uniform_weight_mean_relative.csv', 'RelativeWeightErrors'; ...
           'uniform_weight_relative_by_repeat.csv', 'RelativeByRepeat'; ...
           'uniform_weight_relative_paired.csv', 'RelativePaired'; ...
           'uniform_weight_mse.csv', 'WeightErrors'; ...
           'uniform_weights.csv', 'UniformWeights'; ...
           'volume_weight_statistics.csv', 'VolumeStatistics'; ...
           'area_weight_statistics.csv', 'AreaStatistics'; ...
           'volume_weight_statistics_by_repeat.csv', 'VolumeStatisticsByRepeat'; ...
           'area_weight_statistics_by_repeat.csv', 'AreaStatisticsByRepeat'; ...
           'summary.csv', 'Summary'; ...
           'all_test_cases.csv', 'TestAll'; ...
           'noise_free_test_cases_relative.csv', 'TestCasesRelative'; ...
           'vertex_variance_across_m.csv', 'VarianceTable'; ...
           'all_recovered_weights.csv', 'AllWeights'; ...
           'noise_free_cumulative_vertex_statistics.csv', 'CumulativeStats'; ...
           'noise_free_cumulative_summary.csv', 'CumulativeSummary'; ...
           'noise_free_consecutive_changes.csv', 'ConsecutiveChanges'; ...
           'noise_free_volume_statistics.csv', 'NoiseFreeVolumeStatistics'; ...
           'noise_free_area_statistics.csv', 'NoiseFreeAreaStatistics'; ...
           'noise_free_peak_variance.csv', 'PeakStatistics'; ...
           'solver_diagnostics.csv', 'SolverDiagnostics'; ...
           'prediction_distribution.csv', 'PredictionDistribution'; ...
           'noise_sensitivity.csv', 'NoiseSensitivity'; ...
           'training_size_sensitivity.csv', 'TrainingSizeSensitivity'; ...
           'diagnostic_summary.csv', 'DiagnosticSummary'; ...
           'noise_audit.csv', 'NoiseAudit'; ...
           'objective_comparison.csv', 'ObjectiveComparison'; ...
           'uniform_relative_deviation.csv', 'UniformDeviation'; ...
           'geometric_weight_deviation.csv', 'GeometricDeviation'; ...
           'forward_constraint_audit.csv', 'ForwardAudit'; ...
           'inverse_kkt_diagnostics.csv', 'KKTDiagnostics'; ...
           'reference_prediction_comparison.csv', 'ReferenceComparison'; ...
           'scientific_summary.csv', 'ScientificSummary'; ...
           'weight_distribution_distances.csv', 'DistributionDistances' ...
          };
    for j = 1:size(files, 1)
        name = files{j, 2};
        A = Base.(name);
        B = Requested.(name);
        count = [repmat(Base.N, height(A), 1); repmat(Requested.N, height(B), 1)];
        combined = [table(count, 'VariableNames', {'N'}), [A; B]];
        writetable(combined, fullfile(out, files{j, 1}));
    end
end

function [normal, lengths] = boundary_data(P, B, D, J)
    % Add each Neumann edge to its free endpoints. If one endpoint is
    % fixed, the other gets the full edge length and normal contribution.
    N = size(P, 1);
    normal = zeros(N, 2);
    lengths = zeros(N, 1);
    for k = 1:size(B, 1)
        ids = B(k, :);
        points = P(ids, :);
        if all(points(:, 2) == 0)
            continue
        end
        edge = points(2, :) - points(1, :);
        outward = [edge(2), -edge(1)];
        if dot(outward, mean(points, 1) - 0.5) < 0
            outward = -outward;
        end
        ids = setdiff(ids, D);
        count = numel(ids);
        assert(count > 0, 'A Neumann edge must have a free endpoint.');
        normal(ids, :) = normal(ids, :) + repmat(outward / count, count, 1);
        lengths(ids) = lengths(ids) + norm(outward) / count;
    end
    assert(all(lengths(J) > 0) && abs(sum(lengths) - 3) < 1e-10, ...
        'The Neumann lengths must be positive and add up to three.');
    normal(J, :) = bsxfun(@rdivide, normal(J, :), lengths(J));
end

function [K, dofs] = local_matrices(P, E)
    % Build one least-squares gradient per vertex from its edge neighbors.
    % The strain vector contains exx, eyy and twice exy. Lambda and mu are 1.
    N = size(P, 1);
    C = [3 1 0; 1 3 0; 0 0 1];
    K = cell(N, 1);
    dofs = cell(N, 1);
    from = [E(:, 1); E(:, 2)];
    to = [E(:, 2); E(:, 1)];
    neighbors = sparse(from, to, ones(size(from)), N, N);

    for j = 1:N
        ids = find(neighbors(:, j));
        offsets = bsxfun(@minus, P(ids, :), P(j, :));
        assert(rank(offsets) == 2, 'A vertex has collinear neighbors.');
        gradient = pinv(offsets);
        gradient = [-sum(gradient, 2), gradient];
        ids = [j; ids];

        % A constant must have zero gradient. The coordinates x and y
        % must give the two columns of the identity matrix.
        assert(norm(gradient * ones(numel(ids), 1), inf) < 1e-10, ...
            'A constant field has a nonzero gradient.');
        assert(norm(gradient * P(ids, :) - eye(2), inf) < 1e-10, ...
            'The gradient of a linear field is incorrect.');

        % Keep the x and y components next to each other for every vertex.
        dofs{j} = reshape([2 * ids - 1, 2 * ids]', [], 1);
        strain = zeros(3, numel(dofs{j}));
        strain(1, 1:2:end) = gradient(1, :);
        strain(2, 2:2:end) = gradient(2, :);
        strain(3, 1:2:end) = gradient(2, :);
        strain(3, 2:2:end) = gradient(1, :);
        K{j} = strain' * C * strain;
    end
end

function data = solve_forward(w, model)
    % Use the same solver and error definitions for all weight choices.
    N = model.N;
    free = model.free;
    S = sparse(2 * N, 2 * N);
    for j = 1:N
        ids = model.dofs{j};
        S(ids, ids) = S(ids, ids) + w(j) * model.K{j};
    end

    % Each vertex has two load components and one scalar weight.
    area = kron(w(1:N), ones(2, 1));
    boundary = zeros(N, 1);
    boundary(model.J) = w(N + 1:end);
    lengthWeights = kron(boundary, ones(2, 1));
    loads = bsxfun(@times, area, model.bodyForce) + ...
        bsxfun(@times, lengthWeights, model.traction);
    rhs = loads(free, :);

    % Use positive eigenvalues to get the minimum-norm solution.
    A = full(S(free, free));
    [vectors, diagonal] = eig((A + A') / 2);
    values = diag(diagonal);
    tolerance = size(A, 1) * eps(max(abs(values)));
    keep = values > tolerance;
    assert(min(values) >= -tolerance, 'The system has a significant negative eigenvalue.');
    assert(any(keep), 'The system has no positive eigenvalues.');
    data.rank = sum(keep);
    data.nullity = numel(free) - data.rank;
    data.minimum = min(values);
    data.condition = max(values) / min(values(keep));
    prediction = zeros(size(model.exact));
    basis = vectors(:, keep);
    prediction(free, :) = basis * bsxfun(@rdivide, basis' * rhs, values(keep));
    assert(all(isfinite(prediction(:))), 'The predicted displacement is not finite.');
    data.fixedError = max(max(abs(prediction(model.fixed, :))));

    % Measure the residual on the free components and the error on all vertices.
    residualNorms = sqrt(sum((A * prediction(free, :) - rhs).^2, 1));
    loadNorms = sqrt(sum(rhs.^2, 1));
    data.residual = mean(residualNorms);
    data.relativeResidual = 100 * mean(residualNorms ./ max(loadNorms, realmin));
    difference = prediction - model.exact;
    nodal = reshape(sqrt(sum(reshape(difference.^2, 2, N, []), 1)), N, []);
    data.mae = mean(nodal(:));
    data.rmse = sqrt(mean(nodal(:).^2));
    data.testMAE = mean(nodal, 1)';
    data.testRMSE = sqrt(mean(nodal.^2, 1))';
    data.testRelative = 100 * sqrt(sum(difference.^2, 1))' ./ sqrt(sum(model.exact.^2, 1))';
    assert(all(isfinite(data.testRelative)), 'A relative test error is not finite.');
end

function [summary, tests] = reference_predictions(uniform, geometric, model, test)
    % Reference 1 uses uniform weights. Reference 2 uses cell areas and edge lengths.
    references = {uniform, geometric};
    values = zeros(2, 8);
    cases = zeros(2 * numel(test), 5);
    for k = 1:2
        data = solve_forward(references{k}, model);
        values(k, :) = [k, mean(data.testMAE), data.rmse, mean(data.testRelative), ...
            data.rank, data.nullity, data.condition, data.relativeResidual];
        rows = (k - 1) * numel(test) + (1:numel(test));
        cases(rows, :) = [k * ones(numel(test), 1), test(:), ...
            data.testMAE, data.testRMSE, data.testRelative];
    end
    summary = array2table(values, 'VariableNames', {'ReferenceID', 'TestMAE', ...
        'TestRMSE', 'MeanRelativeL2Percent', 'ForwardRank', 'ForwardNullity', ...
        'EffectiveCondition', 'MeanRelativeResidualPercent'});
    tests = array2table(cases, 'VariableNames', ...
        {'ReferenceID', 'SolutionID', 'MAE', 'RMSE', 'RelativeL2Percent'});
end

function [w, flag, checks] = solve_inverse(R, scale, H, target, w0, options, m, noise, repeat)
    % Find nonnegative weights with total area 1 and total boundary length 3.
    % Scaling the objective by a positive number leaves its minimizers unchanged.
    zero = zeros(size(w0));
    [w, ~, flag, ~, multipliers] = quadprog(2 * R / scale, zero, [], [], ...
        H, target, zero, [], w0, options);
    if flag <= 0 || isempty(w)
        error('quadprog failed for m = %d, noise = %g%%, repeat = %d. Exit flag %d.', ...
            m, noise, repeat, flag);
    end
    sumError = norm(H * w - target, inf);
    assert(all(isfinite(w)) && sumError < 1e-6 && min(w) > -1e-7, ...
        'The recovered weights do not satisfy the constraints.');

    % Check the optimality conditions for the scaled objective.
    gradient = 2 * (R / scale) * w;
    equalityTerm = H' * multipliers.eqlin;
    lower = multipliers.lower;
    stationarity = norm(gradient + equalityTerm - lower, inf);
    magnitude = max([1, norm(gradient, inf), norm(equalityTerm, inf), norm(lower, inf)]);
    checks = [m, noise, repeat, stationarity, stationarity / magnitude, ...
        norm(w .* lower, inf), max(0, -min(lower)), sumError, max(0, -min(w))];
end

function A = expand_boundary_weights(w, J, N)
    A = zeros(N, size(w, 2));
    A(J, :) = w;
end

function M = equilibrium(u, f, t, K, dofs, J, free, N)
    % M times the weights gives the equilibrium residual at the free components.
    M = sparse(2 * N, N + numel(J));
    for j = 1:N
        d = dofs{j};
        M(d, j) = K{j} * u(d);
        q = 2 * j - 1:2 * j;
        M(q, j) = M(q, j) - f(q);
    end
    for j = 1:numel(J)
        q = 2 * J(j) - 1:2 * J(j);
        M(q, N + j) = -t(q);
    end
    M = M(free, :);
end

function [u, f, t] = manufactured(P, n, ex, A)
    % Evaluate the displacement, body force and boundary traction.
    % For lambda = mu = 1, the body force is -Delta u - 2 grad(div u).
    u = monomial(P, ex, [0 0]) * A;
    N = size(P, 1);
    g = zeros(N, 2, 2);
    f = zeros(N, 2);
    for j = 1:2
        d = zeros(1, 2);
        d(j) = 1;
        g(:, :, j) = monomial(P, ex, d) * A;
        f = f - monomial(P, ex, 2 * d) * A;
    end
    for i = 1:2
        for j = 1:2
            d = zeros(1, 2);
            d(i) = d(i) + 1;
            d(j) = d(j) + 1;
            f(:, i) = f(:, i) - 2 * monomial(P, ex, d) * A(:, j);
        end
    end
    tr = g(:, 1, 1) + g(:, 2, 2);
    t = zeros(N, 2);
    for i = 1:2
        for j = 1:2
            t(:, i) = t(:, i) + (g(:, i, j) + g(:, j, i) + (i == j) * tr) .* n(:, j);
        end
    end
end

function M = monomial(P, ex, d)
    % Each column is one monomial. d gives the x and y derivative orders.
    M = ones(size(P, 1), size(ex, 1));
    for k = 1:2
        a = ex(:, k);
        factor = ones(size(a));
        for j = 0:d(k) - 1
            factor = factor .* (a - j);
        end
        M = M .* bsxfun(@times, bsxfun(@power, P(:, k), max(a - d(k), 0)'), factor');
    end
end

function T = weight_statistics(W, sizes, noise, repeats, u)
    % Each row describes the weights for one fit.
    n = size(W, 1);
    rows = numel(sizes) * (1 + (numel(noise) - 1) * repeats);
    A = zeros(rows, 15);
    k = 0;
    for j = 1:numel(noise)
        nr = repeats;
        if noise(j) == 0
            nr = 1;
        end
        for i = 1:numel(sizes)
            for r = 1:nr
                w = W(:, i, j, r);
                k = k + 1;
                A(k, :) = [sizes(i), noise(j), r, mean(w), var(w, 1), std(w, 1), min(w), ...
                    max(w), sum(w), u, 0, 0, u, u, n * u];
            end
        end
    end
    T = array2table(A, 'VariableNames', {'TrainingSize', 'NoisePercent', 'Repeat', ...
        'RecoveredMean', 'RecoveredVariance', 'RecoveredSD', 'RecoveredMin', 'RecoveredMax', ...
        'RecoveredSum', 'UniformMean', 'UniformVariance', 'UniformSD', 'UniformMin', ...
        'UniformMax', 'UniformSum'});
end

function T = summarize_weight_statistics(B, sizes, noise)
    % Average each statistic over the independent repeats.
    [m, p] = ndgrid(sizes, noise);
    A = zeros(numel(m), 13);
    for k = 1:numel(m)
        ix = B.TrainingSize == m(k) & B.NoisePercent == p(k);
        A(k, :) = [sum(ix), mean(B{ix, 4:end}, 1)];
    end
    T = [table(m(:), p(:), 'VariableNames', {'TrainingSize', 'NoisePercent'}), ...
       array2table(A, 'VariableNames', [{'NumRealizations'}, B.Properties.VariableNames(4:end)])];
end

function [solver, predictions, noiseChanges, sizeChanges, summary] = extra_diagnostics(data)
    % Use one row per distinct fit. Match both training sizes by repeat.
    N = data.N;
    sizes = data.sizes;
    noise = data.noise;
    W = data.weights;
    solverRows = [];
    testRows = [];
    noiseRows = [];
    sizeRows = [];
    summaryRows = [];
    for j = 1:numel(noise)
        nr = size(W, 4);
        if noise(j) == 0
            nr = 1;
        end
        for i = 1:numel(sizes)
            for r = 1:nr
                w = W(:, i, j, r);
                v = w(1:N);
                a = w(N + 1:end);
                solverRows(end + 1, :) = [sizes(i), noise(j), r, data.flags(i, j, r), ...
                    data.residual(i, j, r), data.nullity(i, j, r), data.forwardRank(i, j, r), ...
                    data.invCond(i, j, r), data.fwdCond(i, j, r), data.fwdRelResidual(i, j, r), ...
                    data.minEig(i, j, r), abs(sum(v) - 1), abs(sum(a) - 3), min(w)];
                e = data.individual(:, i, j, r);
                f = data.individualRel(:, i, j, r);
                g = data.individualRMSE(:, i, j, r);
                testRows(end + 1, :) = [sizes(i), noise(j), r, mean(e), median(e), std(e), ...
                    max(e), mean(f), median(f), std(f), max(f), mean(g)];
                for t = 1:2
                    if t == 1
                        ix = 1:N;
                    else
                        ix = N + 1:size(W, 1);
                    end
                    ref = W(ix, i, 1, 1);
                    delta = w(ix) - ref;
                    noiseRows(end + 1, :) = [sizes(i), noise(j), r, t, norm(delta), ...
                        100 * norm(delta) / norm(ref), mean(abs(delta)), max(abs(delta))];
                    if i == numel(sizes)
                        ref = W(ix, 1, j, r);
                        delta = w(ix) - ref;
                        sizeRows(end + 1, :) = [sizes(1), sizes(end), noise(j), r, t, ...
                            norm(delta), 100 * norm(delta) / norm(ref), mean(abs(delta)), ...
                            max(abs(delta))];
                    end
                end
            end
            k = solverRows(:, 1) == sizes(i) & solverRows(:, 2) == noise(j);
            b = noiseRows(:, 1) == sizes(i) & noiseRows(:, 2) == noise(j);
            domainChange = noiseRows(b & noiseRows(:, 4) == 1, 6);
            boundaryChange = noiseRows(b & noiseRows(:, 4) == 2, 6);
            summaryRows(end + 1, :) = [sizes(i), noise(j), nr, ...
                mean(testRows(k, 4)), mean(testRows(k, 8)), max(testRows(k, 11)), ...
                std(testRows(k, 8)), mean(domainChange), mean(boundaryChange), ...
                max(solverRows(k, 12)), max(solverRows(k, 13)), min(solverRows(k, 14)), ...
                max(solverRows(k, 10))];
        end
    end
    solver = array2table(solverRows, 'VariableNames', {'TrainingSize', 'NoisePercent', ...
        'Repeat', 'ExitFlag', 'TrainingResidualRMS', 'AugmentedNullity', 'ForwardRank', ...
        'AugmentedEffectiveCondition', 'ForwardEffectiveCondition', ...
        'ForwardMeanRelativeResidualPercent', 'MinStiffnessEigenvalue', 'DomainSumError', ...
        'BoundarySumError', 'MinWeight'});
    predictions = array2table(testRows, 'VariableNames', {'TrainingSize', 'NoisePercent', ...
        'Repeat', 'MeanMAE', 'MedianMAE', 'SDMAE', 'MaxMAE', 'MeanRelativePercent', ...
        'MedianRelativePercent', 'SDRelativePercent', 'MaxRelativePercent', 'MeanTestRMSE'});
    noiseChanges = array2table(noiseRows, 'VariableNames', {'TrainingSize', 'NoisePercent', ...
        'Repeat', 'WeightType', 'AbsoluteL2Change', 'RelativeL2ChangePercent', ...
        'MeanAbsoluteChange', 'MaxAbsoluteChange'});
    sizeChanges = array2table(sizeRows, 'VariableNames', {'PreviousM', 'CurrentM', ...
        'NoisePercent', 'Repeat', 'WeightType', 'AbsoluteL2Change', 'RelativeL2ChangePercent', ...
        'MeanAbsoluteChange', 'MaxAbsoluteChange'});
    summary = array2table(summaryRows, 'VariableNames', {'TrainingSize', 'NoisePercent', ...
        'NumRealizations', 'MeanMAE', 'MeanRelativePercent', 'MaxRelativePercent', ...
        'BetweenRepeatRelativeSD', 'DomainNoiseChangePercent', 'BoundaryNoiseChangePercent', ...
        'MaxDomainSumError', 'MaxBoundarySumError', 'MinWeight', ...
        'MaxForwardMeanRelativeResidualPercent'});
    labels = {'DomainArea'; 'NeumannLength'};
    noiseChanges.WeightType = labels(noiseChanges.WeightType);
    sizeChanges.WeightType = labels(sizeChanges.WeightType);
end

function [P, T, E, B, geoV, h, n, P0, cellAreas] = polygon_mesh(shapeName, N, jitter)
    % Use a fixed seed for each mesh type so the same input gives the same mesh.
    switch shapeName
        case 'Hexagonal'
            rng(1701, 'twister');
            [P0, T, n] = honeycomb_grid(N);
        case 'Quadrilateral'
            rng(1702, 'twister');
            [P0, T, n] = quadrilateral_grid(N);
        otherwise
            error('Unknown mesh type.');
    end
    assert(size(P0, 1) == N && size(unique(P0, 'rows'), 1) == N, ...
        'The mesh must have exactly N distinct vertices.');

    % Each row vector in T lists the vertices of one cell counterclockwise.
    % Close each loop by linking its last vertex back to its first vertex.
    sides = cellfun(@numel, T);
    first = cumsum([1; sides(1:end - 1)]);
    last = first + sides - 1;
    vertex = [T{:}]';
    next = (2:numel(vertex) + 1)';
    next(last) = first;
    cellId = zeros(numel(vertex), 1);
    cellId(first) = 1;
    cellId = cumsum(cellId);

    % E contains only polygon edges. A boundary edge belongs to one cell.
    % Two cells must follow their shared edge in opposite directions.
    edges = [vertex, vertex(next)];
    [E, ~, edgeId] = unique(sort(edges, 2), 'rows');
    count = accumarray(edgeId, 1);
    balance = accumarray(edgeId, sign(edges(:, 2) - edges(:, 1)));
    assert(all(count <= 2 & abs(balance) == 2 - count), ...
        'The cells do not share edges correctly.');
    B = E(count == 1, :);
    assert(N - size(E, 1) + numel(T) == 1, 'The mesh fails the Euler check.');

    % Limit each move to a fraction of the shortest edge at that vertex.
    edgeLengths = sqrt(sum((P0(E(:, 1), :) - P0(E(:, 2), :)).^2, 2));
    shortest = accumarray(E(:), [edgeLengths; edgeLengths], [N, 1], @min);
    assert(all(shortest > 0), 'The mesh has an isolated vertex or an edge of zero length.');
    angleRad = 2 * pi * rand(N, 1);
    radius = jitter * shortest .* sqrt(rand(N, 1));
    shift = [radius .* cos(angleRad), radius .* sin(angleRad)];

    % Keep the corners fixed. Other boundary vertices can slide along their side.
    shift(P0 == 0 | P0 == 1) = 0;
    % Reduce the random move if a cell would lose strict convexity.
    % The original connectivity is never changed by the perturbation.
    for attempt = 1:25
        P = P0 + shift;
        Xtrial = P(vertex, :);
        dtrial = Xtrial(next, :) - Xtrial;
        turns = dtrial(:, 1).*dtrial(next, 2) - dtrial(:, 2).*dtrial(next, 1);
        if all(turns > 0) && all(P(:) >= 0 & P(:) <= 1)
            break
        end
        shift = shift / 2;
    end
    assert(all(P(:) >= 0 & P(:) <= 1) && size(unique(P, 'rows'), 1) == N, ...
        'After the move, all vertices must be distinct and inside the unit square.');
    boundary = unique(B(:));
    assert(isequal(boundary, find(any(P == 0 | P == 1, 2))), ...
        'The boundary vertices must lie on the sides of the square.');
    startPoint = P(B(:, 1), :);
    endPoint = P(B(:, 2), :);
    sameSide = (startPoint == endPoint) & (startPoint == 0 | startPoint == 1);
    degree = accumarray(B(:), 1, [N, 1]);
    assert(all(any(sameSide, 2)) && all(degree(boundary) == 2), ...
        'The boundary edges must form a closed square.');

    % Every turn must be to the left. This also rules out flat corners.
    X = P(vertex, :);
    direction = X(next, :) - X;
    turn = direction(:, 1) .* direction(next, 2) - direction(:, 2) .* direction(next, 1);
    assert(all(turn > 0), 'Each cell must be convex and ordered counterclockwise.');

    % Use the shoelace formula. Give each vertex an equal share of its cell area.
    crossTerm = X(:, 1) .* direction(:, 2) - X(:, 2) .* direction(:, 1);
    cellAreas = accumarray(cellId, crossTerm) / 2;
    share = cellAreas ./ sides;
    geoV = accumarray(vertex, share(cellId), [N, 1]);
    assert(all(cellAreas > 0) && all(geoV > 0) && abs(sum(geoV) - 1) < 1e-10, ...
        'All cell areas must be positive and add up to one.');

    % Every edge and cell must remain local at the N^(-1/2) scale.
    finalLengths = sqrt(sum((P(E(:, 1), :) - P(E(:, 2), :)).^2, 2));
    assert(max(finalLengths) <= 5 / sqrt(N), 'An edge is too long for this mesh size.');
    % h is the largest distance between two vertices of the same cell.
    h = 0;
    other = (1:numel(vertex))';
    for step = 1:floor(max(sides) / 2)
        other = next(other);
        distance = sqrt(sum((X - X(other, :)).^2, 2));
        h = max(h, max(distance));
    end
    assert(h <= 8 / sqrt(N), 'A cell is too large for this mesh size.');
end

function [P, T, n] = quadrilateral_grid(N)
    % Choose a grid with nearly square cells and few extra vertices to add.
    cols = ceil(0.80 * sqrt(N)):floor(sqrt(N));
    rows = floor(N ./ cols);
    remaining = mod(N, cols);
    aspectRatio = (rows - 1) ./ (cols - 1);
    cost = 2 * log(aspectRatio).^2 + remaining ./ (cols - 1);
    capacity = floor((cols - 1)/2) .* floor((rows + 1)/3);
    cost(remaining > capacity) = Inf;
    [best, k] = min(cost);
    assert(isfinite(best), 'No local quadrilateral layout fits this vertex count.');
    nx = cols(k);
    ny = rows(k);
    n = [nx ny];
    extra = remaining(k);

    % List the four corners of each cell, starting at the lower left.
    [x, y] = ndgrid(0:nx - 1, 0:ny - 1);
    P = [x(:) / (nx - 1), y(:) / (ny - 1)];
    id = reshape(1:nx * ny, nx, ny);
    corner = id(1:end - 1, 1:end - 1);
    corner = corner(:);
    cells = [corner, corner + 1, corner + 1 + nx, corner + nx];

    if extra > 0
        % Choose pairs of adjacent cells. No two pairs use the same cell.
        [ix, iy] = ndgrid(2:2:nx - 1, 2:3:ny - 1);
        assert(numel(ix) >= extra, 'Too few cell pairs to add the requested vertices.');
        pick = randperm(numel(ix), extra);
        ix = reshape(ix(pick), [], 1);
        iy = reshape(iy(pick), [], 1);

        % Move the shared lower vertex down and add a new vertex above it.
        lower = ix + (iy - 1) * nx;
        left = lower - 1;
        right = lower + 1;
        upper = nx * ny + (1:extra)';
        P(upper, :) = P(lower, :);
        P(lower, 2) = P(lower, 2) - 0.32 / (ny - 1);
        P(upper, 2) = P(upper, 2) + 0.38 / (ny - 1);

        % Replace each pair by three quadrilaterals.
        pair = ix - 1 + (iy - 1) * (nx - 1);
        cells(pair, :) = [left, lower, right, upper];
        cells(pair + 1, :) = [right, right + nx, lower + nx, upper];
        cells = [cells; lower + nx, left + nx, left, upper];
    end
    T = num2cell(cells, 2);
end

function [P, T, n] = honeycomb_grid(N)
    % Even column counts let us fit the honeycomb to all four sides.
    % Prefer nearly regular hexagons and few extra boundary vertices.
    cols = 8:2:(2 * ceil(sqrt(2 * N) / 2) + 2);
    rows = floor((N - 2) ./ cols) - 1;
    remaining = mod(N - 2, cols);
    aspectRatio = (cols - 1) ./ (sqrt(3) * (rows + 1));
    cost = abs(log(aspectRatio)) + 0.45 * remaining ./ (cols - 2);
    cost(remaining > cols - 2 | rows < 3) = Inf;
    [best, k] = min(cost);
    assert(isfinite(best), 'No honeycomb layout fits the requested vertex count.');
    nx = cols(k);
    ny = rows(k);
    extra = remaining(k);
    n = [nx ny];

    % Alternate the height of neighboring vertices to make zigzag rows.
    [x, y] = ndgrid(0:nx - 1, 1:ny);
    heightOffset = 0.25 * (-1).^(x(:) + y(:));
    % Use a half-height boundary strip instead of a full interior strip.
    % Even the extra boundary links now have the interior edge scale.
    P = [x(:) / (nx - 1), (1.5 * y(:) - 0.75 + heightOffset) / (1.5 * ny)];
    id = zeros(nx, ny + 2);
    id(:, 2:ny + 1) = reshape(1:nx * ny, nx, ny);

    % Join the low points to the bottom and the high points to the top.
    % Including all four corners gives nx + 2 boundary vertices on these sides.
    column = (0:nx - 1)';
    connected = [mod(column + 1, 2) == 1, mod(column + ny, 2) == 0];
    connected([1 end], :) = true;
    for side = 1:2
        % Split the extra vertices between the two sides and space them evenly.
        available = find(~connected(:, side));
        count = floor((extra + side - 1) / 2);
        if count > 0
            select = 1 + floor(((1:count) - 0.5) * numel(available) / count);
            connected(available(select), side) = true;
        end
        columns = find(connected(:, side));
        indices = size(P, 1) + (1:numel(columns))';
        P(indices, :) = [(columns - 1) / (nx - 1), (side - 1) * ones(numel(columns), 1)];
        id(columns, 1 + (side - 1) * (ny + 1)) = indices;
    end

    % Alternate the vertical edges between rows. Close each strip at both ends.
    T = cell((ny + 1) * (nx - 1), 1);
    cellCount = 0;
    for strip = 0:ny
        if strip == 0
            links = find(connected(:, 1))';
        elseif strip == ny
            links = find(connected(:, 2))';
        else
            links = unique([1, find(mod((0:nx - 1) + strip, 2) == 0), nx]);
        end
        % Walk right along the lower row and left along the upper row.
        % Skip empty boundary positions to form the clipped cells.
        for q = 1:numel(links) - 1
            a = links(q);
            b = links(q + 1);
            low = id(a:b, strip + 1);
            high = id(b:-1:a, strip + 2);
            cellCount = cellCount + 1;
            T{cellCount} = [low(low > 0); high(high > 0)]';
        end
    end
    T = T(1:cellCount);
    assert(any(cellfun(@numel, T) == 6), 'The mesh has no hexagons.');
end

function Info = cell_complex_information(P, T, E, B, D, J, free, cellAreas, h, jitter, Nrequested)
    % Check the mesh and record its size and boundary lengths.
    N = size(P, 1);
    boundaryCount = numel(unique(B(:)));
    isDirichlet = all(ismember(B, D), 2);
    lengths = sqrt(sum((P(B(:, 2), :) - P(B(:, 1), :)).^2, 2));
    meshEuler = N - size(E, 1) + numel(T);
    boundaryEuler = boundaryCount - size(B, 1);
    sides = cellfun(@numel, T);
    assert(meshEuler == 1 && boundaryEuler == 0, 'The mesh fails the topology check.');
    assert(abs(sum(lengths) - 4) < 1e-10 && abs(sum(lengths(isDirichlet)) - 1) < 1e-10, ...
        'The perimeter must be 4 and the Dirichlet boundary length must be 1.');

    % Measure all edges, including links from the boundary to the interior.
    allLengths = sqrt(sum((P(E(:, 2), :) - P(E(:, 1), :)).^2, 2));
    onBoundary = ismember(E, unique(B(:)));
    mixed = sum(onBoundary, 2) == 1;
    interior = ~any(onBoundary, 2);
    % Each row pairs a label with its value. DOFs are degrees of freedom.
    data = {
        'Total vertices',                 N
        'Total edges',                    size(E, 1)
        'Total cells',                    numel(T)
        'Quadrilaterals',                 sum(sides == 4)
        'Pentagons',                      sum(sides == 5)
        'Hexagons',                       sum(sides == 6)
        'Interior vertices',              N - boundaryCount
        'Boundary vertices',              boundaryCount
        'Boundary edges',                 size(B, 1)
        'Boundary vertices (%)',          100 * boundaryCount / N
        'Dirichlet vertices',             numel(D)
        'Neumann vertices',               numel(J)
        'Dirichlet edges',                sum(isDirichlet)
        'Neumann edges',                  sum(~isDirichlet)
        'Euler characteristic (complex)', meshEuler
        'Euler characteristic (boundary)', boundaryEuler
        'Domain area',                    sum(cellAreas)
        'Total boundary length',          sum(lengths)
        'Dirichlet boundary length',      sum(lengths(isDirichlet))
        'Neumann boundary length',        sum(lengths(~isDirichlet))
        'Total displacement DOFs',        2 * N
        'Free displacement DOFs',         numel(free)
        'Constrained displacement DOFs',  2 * N - numel(free)
        'Unknown domain weights',         N
        'Unknown boundary weights',       numel(J)
        'Total unknown weights',          N + numel(J)
        'Requested total vertices',       Nrequested
        'Maximum edge length',            max(allLengths)
        'Minimum edge length',            min(allLengths)
        'Mean edge length',               mean(allLengths)
        'Maximum boundary-interior edge', max([0; allLengths(mixed)])
        'Maximum interior edge',          max([0; allLengths(interior)])
        'Maximum boundary edge',          max(lengths)
        'Max edge times sqrt(N)',         max(allLengths)*sqrt(N)
        'Cell diameter times sqrt(N)',    h*sqrt(N)
        'Maximum cell diameter',          h
        'Maximum perturbation fraction',  jitter
    };
    Quantity = data(:, 1);
    Value = cell2mat(data(:, 2));
    Info = table(Quantity, Value);
end

function ok = plot_pair(A, B, shapeName, out, offset)
    % Draw the five figures for one mesh type. A always has 100 vertices.
    sameSettings = isequal(A.sizes, B.sizes) && isequal(A.noise, B.noise);
    assert(A.N == 100 && B.N > 100 && sameSettings && isequal(A.test, B.test), ...
        'The two meshes must use the same test fields and training settings.');

    pair = {A, B};
    names = {'figure1_weights', 'figure2_test_error', ...
        'figure3_uniform_weight_mse', 'figure4_uniform_weight_mean_relative', ...
        'figure5_combined_statistics'};
    captions = { ...
        'Recovered weights at 0% displacement noise', ...
        sprintf('Displacement errors for %d test fields', numel(A.test)), ...
        'Mean squared error (MSE) between recovered and uniform weights', ...
        'Mean absolute relative deviation from uniform weights', ...
        sprintf('Weight statistics at 0%% displacement noise (m = %d and %d)', ...
            A.sizes(1), A.sizes(2))};

    logFile = fullfile(out, 'graphics_errors.txt');
    if exist(logFile, 'file')
        delete(logFile);
    end
    ok = true;
    for k = 1:numel(names)
        try
            heading = [shapeName ' mesh   |   ' captions{k}];
            showMesh = (k == 1 || k == 5);
            [fig, scale] = comparison_window(offset + k, heading, showMesh);
            if showMesh
                spatial_pair(fig, pair, k, scale);
            else
                heatmap_pair(fig, pair, k, scale, heading);
            end
            drawnow;
        catch err
            ok = false;
            report_plot_error(logFile, k, 'drawing', err);
            continue
        end

        % Try both formats even if the first export fails.
        for extension = {'.fig', '.png'}
            fileName = fullfile(out, [names{k} extension{1}]);
            try
                export_plot(fig, fileName, extension{1});
            catch err
                ok = false;
                report_plot_error(logFile, k, [extension{1} ' export'], err);
            end
        end
    end
end

function [fig, scale] = comparison_window(number, heading, showMesh)
    % Scale the window and text together on small screens.
    if showMesh
        windowSize = [1260 660];
    else
        windowSize = [1260 780];
    end
    screen = get(0, 'ScreenSize');
    factor = 1;
    if screen(3) > 100 && screen(4) > 150
        room = screen(3:4) - [40 125];
        factor = max(0.55, min([1, room ./ windowSize]));
    end
    windowSize = round(factor * windowSize);
    scale = factor * 96 / get(0, 'ScreenPixelsPerInch');

    % Reuse only this program's windows. Leave other figures open.
    tag = sprintf('elasticity_square_validation_figure_%d', number);
    existing = findall(0, 'Type', 'figure', 'Tag', tag);
    if isempty(existing)
        fig = figure('Visible', 'off');
    else
        fig = existing(1);
        clf(fig, 'reset');
    end
    set(fig, 'Tag', tag, 'Color', 'w', 'Name', heading, 'NumberTitle', 'off', ...
        'Units', 'pixels', 'Position', [20 48 windowSize], ...
        'PaperPositionMode', 'auto', 'Visible', 'on', 'Colormap', parula(256));
    if showMesh
        annotation(fig, 'textbox', [0.01 0.929 0.98 0.067], 'String', heading, ...
            'Interpreter', 'none', 'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', 'FontSize', 15 * scale, ...
            'FontWeight', 'bold', 'Margin', 0);
    end
end

function spatial_pair(fig, pair, k, scale)
    % The top row shows 100 vertices. The bottom row shows the requested count.
    % Each row starts with the mesh, then two area maps and two length maps.
    if k == 1
        labels = arrayfun(@(m) sprintf('m = %d', m), pair{1}.sizes, ...
            'UniformOutput', false);
    else
        labels = {'mean', 'variance'};
    end
    titles = {['Domain area, ' labels{1}], ['Domain area, ' labels{2}], ...
        ['Neumann length, ' labels{1}], ['Neumann length, ' labels{2}]};

    % Each column uses the same color limits for both meshes.
    values = cell(2, 4);
    limits = zeros(1, 4);
    for row = 1:2
        mesh = pair{row};
        if k == 1
            data = mesh.weights(:, :, 1, 1);
        else
            data = [mesh.CumMean(:, 1), mesh.CumVar(:, 1)];
        end
        assert(all(isfinite(data(:))), 'The weight data contain invalid values.');
        values{row, 1} = data(1:mesh.N, 1);
        values{row, 2} = data(1:mesh.N, 2);
        values{row, 3} = data(mesh.N + 1:end, 1);
        values{row, 4} = data(mesh.N + 1:end, 2);
        for col = 1:4
            limits(col) = max(limits(col), max(values{row, col}));
        end
    end
    if k == 1
        % Compare both training sizes on the same scale for each weight type.
        limits(1:2) = max(limits(1:2));
        limits(3:4) = max(limits(3:4));
    end
    limits(limits == 0) = eps;

    for row = 1:2
        mesh = pair{row};
        y = 0.565 - 0.415 * (row - 1);
        ax = axes('Parent', fig, 'Position', [0.032 y 0.164 0.307]);
        mesh_panel(ax, mesh, scale);
        markerSize = max(2, min(24, 6500 / mesh.N)) * scale^2;
        for col = 1:4
            x = 0.032 + 0.196 * col;
            position = [x y 0.164 0.307];
            ax = axes('Parent', fig, 'Position', position);
            if col <= 2
                ids = 1:mesh.N;
            else
                ids = mesh.J;
            end
            points = mesh.P(ids, :);
            scatter(ax, points(:, 1), points(:, 2), markerSize, values{row, col}, 'filled');
            format_square(ax, scale);
            set(ax, 'CLim', [0 limits(col)]);
            if row == 1
                title(ax, titles{col}, 'FontSize', 10.5 * scale);
            else
                colorScale = colorbar(ax, 'southoutside');
                set(colorScale, 'Units', 'normalized', 'FontSize', 9 * scale, ...
                    'Position', [x + 0.012, 0.073, 0.14, 0.015]);
                set(ax, 'Position', position);
                ticks = limits(col) * [0 0.5 1];
                tickText = arrayfun(@(v) sprintf('%.3g', v), ticks, 'UniformOutput', false);
                set(colorScale, 'Ticks', ticks, 'TickLabels', tickText);
            end
        end
    end
    annotation(fig, 'textbox', [0.012 0.024 0.204 0.07], ...
        'String', 'Red points mark y = 0 (Dirichlet)', 'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontSize', 10 * scale, 'Margin', 0);
end

function mesh_panel(ax, mesh, scale)
    % Draw only polygon edges. A NaN separates adjacent line segments.
    first = mesh.P(mesh.E(:, 1), :);
    last = mesh.P(mesh.E(:, 2), :);
    gap = nan(size(first, 1), 1);
    x = [first(:, 1), last(:, 1), gap]';
    y = [first(:, 2), last(:, 2), gap]';
    line('Parent', ax, 'XData', x(:), 'YData', y(:), ...
        'Color', [0.37 0.45 0.52], 'LineWidth', 0.65 * scale);
    hold(ax, 'on');
    fixed = mesh.P(mesh.D, :);
    scatter(ax, fixed(:, 1), fixed(:, 2), 14 * scale^2, 'r', 'filled');
    hold(ax, 'off');
    format_square(ax, scale);
    title(ax, sprintf('N = %d', mesh.N), 'FontSize', 12 * scale);
    xlabel(ax, 'x');
    ylabel(ax, 'y');
end

function format_square(ax, scale)
    set(ax, 'XLim', [-0.04 1.04], 'YLim', [-0.04 1.04], ...
        'DataAspectRatio', [1 1 1], 'XTick', [0 1], 'YTick', [0 1], ...
        'FontSize', 9 * scale, 'Box', 'on');
    view(ax, 2);
    grid(ax, 'on');
end

function heatmap_pair(fig, pair, k, scale, heading)
    % All positions use the same 1260 by 780 layout, including the legends.
    % This keeps the two meshes aligned when the figure is printed.
    switch k
        case 2
            fields = {'MAE', 'REL'};
            rowTitles = {'Mean absolute error (MAE)', 'Mean relative L_2 error'};
            units = {'MAE', 'Relative error (%)'};
            formats = {'number', 'percent'};
        case 3
            fields = {'MSEV', 'MSEA'};
            rowTitles = {'Domain area weights', 'Neumann boundary length weights'};
            units = {'MSE', 'MSE'};
            formats = {'scientific', 'scientific'};
        case 4
            fields = {'MAPEV', 'MAPEA'};
            rowTitles = {'Domain area weights', 'Neumann boundary length weights'};
            units = {'Deviation (%)', 'Deviation (%)'};
            formats = {'percent', 'percent'};
    end

    % Draw fixed labels on a separate layer. The four panels have equal sizes.
    ink = [0.07 0.16 0.24];
    muted = [0.25 0.34 0.42];
    canvas = axes('Parent', fig, 'Units', 'normalized', 'Position', [0 0 1 1], ...
        'Visible', 'off', 'XLim', [0 1260], 'YLim', [0 780], 'YDir', 'reverse', ...
        'NextPlot', 'add');
    map_label(canvas, 630, 33, heading, 18 * scale, ink, 'center', 'bold');
    note = 'Darker cells show larger values. Both meshes use the same scale in each row.';
    map_label(canvas, 630, 68, note, 11.5 * scale, muted, 'center', 'normal');

    left = [106 613];
    width = 444;
    height = 184;
    for col = 1:2
        label = sprintf('N = %d vertices', pair{col}.N);
        map_label(canvas, left(col) + width / 2, 112, label, 15 * scale, ink, 'center', 'bold');
    end
    map_label(canvas, 1160, 112, 'Color scale', 12 * scale, ink, 'center', 'bold');
    line('Parent', canvas, 'XData', [32 1228], 'YData', [137 137], ...
        'Color', [0.76 0.82 0.86], 'LineWidth', 0.8);

    colors = error_colors();
    for row = 1:2
        field = fields{row};
        data = {mean(pair{1}.(field), 3), mean(pair{2}.(field), 3)};
        values = [data{1}(:); data{2}(:)];
        assert(all(isfinite(values)) && all(values >= 0), 'Invalid heat map values.');
        limits = [min(values), max(values)];
        % Very different mesh sizes can give MSE values many orders apart.
        % Only the colors change on a log scale. Cell labels show the raw MSE.
        useLog = k == 3 && limits(1) > 0 && limits(2) / limits(1) >= 20;
        if useLog
            limits = log10(limits);
        end

        top = 194 + (row - 1) * 294;
        map_label(canvas, left(1), top - 28, rowTitles{row}, 14 * scale, ink, 'left', 'bold');
        for col = 1:2
            box = [left(col), top, width, height];
            draw_error_panel(fig, box, data{col}, limits, useLog, colors, formats{row}, ...
                pair{col}, row, col, scale);
        end
        draw_error_legend(canvas, top, height, limits, useLog, colors, ...
            units{row}, formats{row}, scale);
    end
end

function colors = error_colors()
    % Light colors mark small errors. Dark colors mark large errors.
    stops = [239 248 248; 173 225 220; 70 177 179; 29 112 146; 15 48 92] / 255;
    colors = interp1(0:4, stops, linspace(0, 4, 256)', 'linear');
end

function draw_error_panel(fig, box, data, limits, useLog, colors, fmt, mesh, row, col, scale)
    % Use m = 30 on top and m = 50 below. Noise increases from left to right.
    nRows = numel(mesh.sizes);
    nCols = numel(mesh.noise);
    assert(isequal(size(data), [nRows nCols]), 'The heat map has the wrong size.');
    position = [box(1) / 1260, 1 - (box(2) + box(4)) / 780, ...
        box(3) / 1260, box(4) / 780];
    ink = [0.07 0.16 0.24];
    noiseLabels = arrayfun(@(v) sprintf('%g%%', v), mesh.noise, 'UniformOutput', false);
    sizeLabels = arrayfun(@num2str, mesh.sizes, 'UniformOutput', false);
    ax = axes('Parent', fig, 'Units', 'normalized', 'Position', position, ...
        'NextPlot', 'add', 'Box', 'off', 'TickLength', [0 0], 'YDir', 'reverse', ...
        'XLim', [0.5 nCols + 0.5], 'YLim', [0.5 nRows + 0.5], ...
        'XTick', 1:nCols, 'YTick', 1:nRows, 'XTickLabel', noiseLabels, ...
        'YTickLabel', sizeLabels, 'XColor', ink, 'YColor', ink, ...
        'FontName', 'Arial', 'FontSize', 12 * scale, 'LineWidth', 0.65 * scale);
    if col == 1
        ylabel(ax, 'Training fields (m)', 'FontSize', 12 * scale, 'Color', ink);
    end
    if row == 2
        xlabel(ax, 'Noise in training displacements (%)', ...
            'FontSize', 12 * scale, 'Color', ink);
    end

    for i = 1:nRows
        for j = 1:nCols
            value = data(i, j);
            colorValue = value;
            if useLog
                colorValue = log10(value);
            end
            if limits(1) == limits(2)
                fraction = 0.5;
            else
                fraction = (colorValue - limits(1)) / diff(limits);
            end
            index = 1 + round((size(colors, 1) - 1) * min(1, max(0, fraction)));
            fill = colors(index, :);
            patch('Parent', ax, 'XData', j + [-0.5 0.5 0.5 -0.5], ...
                'YData', i + [-0.5 -0.5 0.5 0.5], 'FaceColor', fill, ...
                'EdgeColor', [1 1 1], 'LineWidth', 1.8 * scale);

            % Pick the more legible text color for this cell.
            linear = ((fill + 0.055) / 1.055).^2.4;
            low = fill <= 0.04045;
            linear(low) = fill(low) / 12.92;
            luminance = linear * [0.2126; 0.7152; 0.0722];
            if luminance < 0.179
                textColor = [1 1 1];
            else
                textColor = [0 0 0];
            end
            label = error_label(value, fmt);
            map_label(ax, j, i, label, 13 * scale, textColor, 'center', 'bold');
        end
    end
end

function draw_error_legend(ax, top, height, limits, useLog, colors, unit, fmt, scale)
    % A separate color key for each metric keeps both panels the same width.
    ink = [0.07 0.16 0.24];
    if useLog
        unit = 'MSE (log scale)';
    end
    map_label(ax, 1160, top - 28, unit, 11 * scale, ink, 'center', 'bold');

    if limits(1) == limits(2)
        % A constant field needs a single swatch and one value.
        colors(:,:) = repmat(colors(129, :), size(colors, 1), 1);
        fractions = 0.5;
    else
        fractions = 0:0.25:1;
    end

    % True RGB values keep the legend independent of MATLAB colorbar placement.
    n = size(colors, 1);
    key = repmat(reshape(flipud(colors), [n 1 3]), [1 2 1]);
    image('Parent', ax, 'XData', [1099 1109], ...
        'YData', top + height * [0.5 / n, 1 - 0.5 / n], 'CData', key);
    for fraction = fractions
        y = top + height * (1 - fraction);
        value = limits(1) + fraction * diff(limits);
        if useLog
            value = 10^value;
        end
        line('Parent', ax, 'XData', [1114 1121], 'YData', [y y], ...
            'LineWidth', 0.8 * scale, 'Color', ink);
        map_label(ax, 1128, y, error_label(value, fmt), 10.5 * scale, ink, 'left', 'normal');
    end
end

function label = error_label(value, fmt)
    % Use a short power of ten for MSE and for very small or large values.
    if value == 0
        label = '0';
    elseif strcmp(fmt, 'scientific') || value < 0.01 || value >= 1000
        parts = sprintf('%.2e', value);
        splitAt = find(parts == 'e', 1);
        exponent = str2double(parts(splitAt + 1:end));
        label = sprintf('%s \\times 10^{%d}', parts(1:splitAt - 1), exponent);
    else
        label = sprintf('%.2f', value);
    end
    if strcmp(fmt, 'percent')
        label = [label '%'];
    end
end

function map_label(ax, x, y, label, fontSize, color, align, weight)
    text(ax, x, y, label, 'Interpreter', 'tex', 'FontName', 'Arial', ...
        'FontSize', fontSize, 'FontWeight', weight, 'Color', color, ...
        'HorizontalAlignment', align, 'VerticalAlignment', 'middle', 'Clipping', 'off');
end

function export_plot(fig, fileName, extension)
    % Replace an earlier figure only after the new file has been written.
    tempFile = [tempname(fileparts(fileName)) extension];
    try
        if strcmp(extension, '.fig')
            savefig(fig, tempFile);
        else
            print(fig, tempFile, '-dpng', '-r300');
        end
        info = dir(tempFile);
        assert(~isempty(info) && info(1).bytes > 0, 'The export file is empty.');
        [moved, message] = movefile(tempFile, fileName);
        if ~moved
            error('Cannot save the figure. %s', message);
        end
    catch err
        if exist(tempFile, 'file')
            delete(tempFile);
        end
        rethrow(err);
    end
end

function report_plot_error(logFile, k, step, err)
    warning('Figure %d failed during %s. %s', k, step, err.message);
    fid = fopen(logFile, 'a');
    if fid >= 0
        details = getReport(err, 'extended', 'hyperlinks', 'off');
        fprintf(fid, 'Figure %d (%s)\n%s\n', k, step, details);
        fclose(fid);
    else
        warning('Could not write the figure error log to %s.', logFile);
    end
end

function [BestValue, BestPosition, Convergence] = FVO(N, MaxFEs, lb, ub, dim, fobj)

validate_inputs(N, MaxFEs, lb, ub, dim, fobj);

if isscalar(lb), lb = lb * ones(1, dim); end
if isscalar(ub), ub = ub * ones(1, dim); end
lb = reshape(lb, 1, dim);
ub = reshape(ub, 1, dim);
span = ub - lb;

N0 = round(N);
N = N0;
Nmin = max(4, ceil(sqrt(N0)));
X = fvo_population_init(N, dim, lb, ub);
fitness = inf(N, 1);
Convergence = inf(1, MaxFEs);
BestValue = inf;
BestPosition = X(1, :);
fe = 0;

for i = 1:N
    fitness(i) = fobj(X(i, :));
    fe = fe + 1;
    if fitness(i) < BestValue
        BestValue = fitness(i);
        BestPosition = X(i, :);
    end
    Convergence(fe) = BestValue;
end

archiveX = zeros(0, dim);
memorySize = ceil(sqrt(N0));
memoryF = ones(memorySize, 1) / 2;
memoryA = ones(memorySize, 1) / sqrt(dim);
memoryIndex = 1;
directionSign = ones(1, dim);

while fe < MaxFEs
    [fitness, order] = sort(fitness, 'ascend');
    X = X(order, :);
    if fitness(1) < BestValue
        BestValue = fitness(1);
        BestPosition = X(1, :);
    end

    eliteCount = max(2, ceil(sqrt(N)));

    qualityFitness = (fitness - fitness(1)) ./ ...
        (fitness(end) - fitness(1) + eps);
    qualityRank = (0:N-1)' ./ max(1, N - 1);
    contrast = (median(fitness) - fitness(1)) / ...
        (fitness(end) - fitness(1) + eps);
    quality = contrast * qualityFitness + (1 - contrast) * qualityRank;
    refractiveIndex = 1 + (1 - quality);

    focusWeights = refractiveIndex(1:eliteCount) .^ 2;
    focusCenter = (focusWeights' * X(1:eliteCount, :)) ./ ...
        (sum(focusWeights) + eps);

    referencePool = [X; archiveX];
    trialX = X;
    trialFitness = fitness;
    successfulF = [];
    successfulA = [];
    fitnessGains = [];

    for i = 1:N
        if fe >= MaxFEs, break; end

        memorySlot = randi(memorySize);
        samplingWidth = 1 / sqrt(N0);

        propagationScale = memoryF(memorySlot) + ...
            samplingWidth * tan(pi * (rand - 0.5));
        retryCount = 0;
        while propagationScale <= 0 && retryCount < memorySize
            propagationScale = memoryF(memorySlot) + ...
                samplingWidth * tan(pi * (rand - 0.5));
            retryCount = retryCount + 1;
        end
        propagationScale = min(1, max(samplingWidth, propagationScale));

        apertureRatio = memoryA(memorySlot) + samplingWidth * randn;
        apertureRatio = min(1, max(1 / dim, apertureRatio));

        eliteIndex = randi(eliteCount);
        populationIndex = randi(N);
        while populationIndex == i && N > 1
            populationIndex = randi(N);
        end
        referenceIndex = randi(size(referencePool, 1));

        pathA = X(populationIndex, :) - X(i, :);
        pathB = X(i, :) - referencePool(referenceIndex, :);
        opticalLengthA = refractiveIndex(i) * norm(pathA ./ span);
        opticalLengthB = refractiveIndex(i) * norm(pathB ./ span);
        qualityWeight = quality(i) * rand;
        normalizedOPD = abs(opticalLengthA - opticalLengthB) / ...
            (opticalLengthA + opticalLengthB + eps);
        phaseConsistency = cos(2 * pi * normalizedOPD);

        guide = (1 - qualityWeight) * (X(eliteIndex, :) - X(i, :)) + ...
            qualityWeight * (focusCenter - X(i, :));
        axialConsistency = max(0, dot(pathA - pathB, guide) / ...
            ((norm(pathA - pathB) + eps) * (norm(guide) + eps)));
        visibility = max(0, 1 - dim * normalizedOPD)^2 * axialConsistency;
        phaseCandidate = qualityWeight^2 * max(0, phaseConsistency) * ...
            visibility * (pathA - pathB);
        projection = dot(phaseCandidate, guide) / ...
            (dot(guide, guide) + eps);
        if projection <= 0
            phaseCorrection = zeros(1, dim);
        else
            phaseCorrection = min(1, projection) * guide;
        end

        interference = pathA + pathB + phaseCorrection;
        propagationIncrement = propagationScale * (guide + interference);
        incrementNorm = norm(propagationIncrement);
        incrementLimit = norm(span);
        if incrementNorm > incrementLimit
            propagationIncrement = propagationIncrement * ...
                (incrementLimit / (incrementNorm + eps));
        end

        apertureMask = rand(1, dim) < apertureRatio;
        apertureMask(randi(dim)) = true;
        candidate = X(i, :);
        candidate(apertureMask) = candidate(apertureMask) + ...
            propagationIncrement(apertureMask);
        candidate = min(max(candidate, lb), ub);

        candidateFitness = fobj(candidate);
        fe = fe + 1;
        if candidateFitness < fitness(i)
            trialX(i, :) = candidate;
            trialFitness(i) = candidateFitness;
            archiveX = [archiveX; X(i, :)];
            gain = fitness(i) - candidateFitness;
            successfulF = [successfulF; propagationScale];
            successfulA = [successfulA; apertureRatio];
            fitnessGains = [fitnessGains; gain];
            if candidateFitness < BestValue
                BestValue = candidateFitness;
                BestPosition = candidate;
            end
        end
        Convergence(fe) = BestValue;
    end

    X = trialX;
    fitness = trialFitness;

    if fe < MaxFEs
        [fitness, order] = sort(fitness, 'ascend');
        X = X(order, :);
        localCount = min(eliteCount, N);
        localFocusCenter = mean(X(1:localCount, :), 1);
        localAperture = median(abs(X(1:localCount, :) - ...
            localFocusCenter), 1);
        cooling = sqrt(max(0, 1 - fe / MaxFEs));
        localAperture = max(localAperture * cooling, ...
            span / max(MaxFEs, dim));

        if isempty(fitnessGains)
            selectedDimension = mod(fe, dim) + 1;
            variationalSign = directionSign(selectedDimension);
        else
            effectiveRays = sum(fitnessGains)^2 / ...
                (sum(fitnessGains .^ 2) + eps);
            [~, selectedDimension] = max(localAperture ./ span);
            if effectiveRays >= sqrt(eliteCount)
                variationalSign = sign(localFocusCenter(selectedDimension) - ...
                    BestPosition(selectedDimension));
                if variationalSign == 0, variationalSign = 1; end
            else
                selectedDimension = mod(fe, dim) + 1;
                variationalSign = 2 * (rand < 0.5) - 1;
            end
        end

        candidate = BestPosition;
        candidate(selectedDimension) = candidate(selectedDimension) + ...
            variationalSign * localAperture(selectedDimension);
        candidate = min(max(candidate, lb), ub);
        candidateFitness = fobj(candidate);
        fe = fe + 1;

        if candidateFitness < fitness(1)
            X(1, :) = candidate;
            fitness(1) = candidateFitness;
            BestValue = candidateFitness;
            BestPosition = candidate;
            directionSign(selectedDimension) = variationalSign;
        else
            directionSign(selectedDimension) = -variationalSign;
        end
        Convergence(fe) = BestValue;
    end

    if ~isempty(fitnessGains)
        gainWeights = fitnessGains / (sum(fitnessGains) + eps);
        effectiveRays = sum(fitnessGains)^2 / ...
            (sum(fitnessGains .^ 2) + eps);
        if effectiveRays >= sqrt(eliteCount)
            memoryF(memoryIndex) = sum(gainWeights .* successfulF .^ 2) / ...
                (sum(gainWeights .* successfulF) + eps);
        else
            memoryF(memoryIndex) = sum(gainWeights .* successfulF);
        end
        memoryA(memoryIndex) = sum(gainWeights .* successfulA .^ 2) / ...
            (sum(gainWeights .* successfulA) + eps);
    else
        populationSpread = median(std(X, 0, 1) ./ span);
        if populationSpread > 1 / sqrt(dim)
            memoryA(memoryIndex) = 1 / sqrt(2);
        else
            memoryA(memoryIndex) = 1 / sqrt(dim);
        end
        memoryF(memoryIndex) = median(memoryF);
    end
    memoryIndex = memoryIndex + 1;
    if memoryIndex > memorySize, memoryIndex = 1; end

    targetPopulation = max(Nmin, round(N0 - (N0 - Nmin) * ...
        fe / MaxFEs));
    if N > targetPopulation
        [fitness, order] = sort(fitness, 'ascend');
        X = X(order, :);
        N = targetPopulation;
        X = X(1:N, :);
        fitness = fitness(1:N);
    end

    archiveCapacity = max(N, N0);
    if size(archiveX, 1) > archiveCapacity
        retained = randperm(size(archiveX, 1), archiveCapacity);
        archiveX = archiveX(retained, :);
    end
end

Convergence(fe+1:end) = BestValue;
end

function X = fvo_population_init(N, dim, lb, ub)
cloudSize = max(N, N * ceil(sqrt(N)));
cloud = rand(cloudSize, dim);
try
    [~, centers] = kmeans(cloud, N, 'MaxIter', 20, ...
        'Replicates', 1, 'Display', 'off');
catch
    centers = rand(N, dim);
end
X = lb + centers .* (ub - lb);
end

function validate_inputs(N, MaxFEs, lb, ub, dim, fobj)
validateattributes(N, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'integer', '>=', 6}, mfilename, 'N');
validateattributes(MaxFEs, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'integer', '>=', N}, ...
    mfilename, 'MaxFEs');
validateattributes(dim, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'integer', 'positive'}, mfilename, 'dim');
if ~isa(fobj, 'function_handle')
    error('FVO:InvalidObjective', 'fobj must be a function handle.');
end
if ~(isscalar(lb) || numel(lb) == dim) || ...
        ~(isscalar(ub) || numel(ub) == dim)
    error('FVO:InvalidBounds', ...
        'Each bound must be scalar or contain dim elements.');
end
lbCheck = lb(:);
ubCheck = ub(:);
if isscalar(lbCheck), lbCheck = repmat(lbCheck, dim, 1); end
if isscalar(ubCheck), ubCheck = repmat(ubCheck, dim, 1); end
if any(~isfinite(lbCheck)) || any(~isfinite(ubCheck)) || ...
        any(ubCheck <= lbCheck)
    error('FVO:InvalidBounds', ...
        'Bounds must be finite and satisfy ub > lb in every dimension.');
end
end

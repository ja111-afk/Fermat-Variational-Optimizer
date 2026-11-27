function [BestValue, Xbest, Conv] = FVO(N, T, lb, ub, dim, Fun)
% Evaluation-budget implementation used in the revised FVO study.
N0 = max(6, min(round(N), T));
if isscalar(lb), lb = lb * ones(1, dim); end
if isscalar(ub), ub = ub * ones(1, dim); end
lb = reshape(lb, 1, dim);
ub = reshape(ub, 1, dim);
span = ub - lb;
span(span <= 0) = 1;
N = N0;
Nmin = max(4, ceil(sqrt(N0)));
X = vfpo_pi_init(N, dim, lb, ub);
fit = inf(N, 1);
Conv = inf(1, T);
BestValue = inf;
Xbest = X(1, :);
fe = 0;
for i = 1:N
    fit(i) = Fun(X(i, :));
    fe = fe + 1;
    if fit(i) < BestValue
        BestValue = fit(i);
        Xbest = X(i, :);
    end
    Conv(fe) = BestValue;
end
archiveX = zeros(0, dim);
archiveCap = N0;
H = ceil(sqrt(N0));
memF = ones(H, 1) / 2;
memA = ones(H, 1) / sqrt(dim);
memPos = 1;
axisPhase = ones(1, dim);
while fe < T
    [fit, order] = sort(fit, 'ascend');
    X = X(order, :);
    if fit(1) < BestValue
        BestValue = fit(1);
        Xbest = X(1, :);
    end
    bestBefore = BestValue;
    pCount = max(2, ceil(sqrt(N)));
    qf = (fit - fit(1)) ./ (fit(end) - fit(1) + eps);
    qr = (0:N-1)' ./ max(1, N - 1);
    contrast = (median(fit) - fit(1)) / (fit(end) - fit(1) + eps);
    q = contrast * qf + (1 - contrast) * qr;
    nref = 1 + (1 - q);
    cw = nref(1:pCount) .^ 2;
    caustic = (cw' * X(1:pCount, :)) ./ (sum(cw) + eps);
    memoryX = [X; archiveX];
    newX = X;
    newFit = fit;
    goodF = [];
    goodA = [];
    goodD = [];
    for i = 1:N
        if fe >= T, break; end
        m = randi(H);
        width = 1 / sqrt(N0);
        F = memF(m) + width * tan(pi * (rand - 0.5));
        guard = 0;
        while F <= 0 && guard < H
            F = memF(m) + width * tan(pi * (rand - 0.5));
            guard = guard + 1;
        end
        F = min(1, max(width, F));
        A = memA(m) + width * randn;
        A = min(1, max(1 / dim, A));
        p = randi(pCount);
        r1 = randi(N);
        while r1 == i && N > 1
            r1 = randi(N);
        end
        r2 = randi(size(memoryX, 1));
        a = X(r1, :) - X(i, :);
        b = X(i, :) - memoryX(r2, :);
        C = q(i) * rand;
        guide = (1 - C) * (X(p, :) - X(i, :)) + C * (caustic - X(i, :));
        fringe = a + b;
        ray = F * (guide + fringe);
        rayNorm = norm(ray);
        limit = norm(span);
        if rayNorm > limit
            ray = ray * (limit / (rayNorm + eps));
        end
        pass = rand(1, dim) < A;
        pass(randi(dim)) = true;
        z = X(i, :);
        z(pass) = z(pass) + ray(pass);
        z = min(max(z, lb), ub);
        fz = Fun(z);
        fe = fe + 1;
        if fz < fit(i)
            newX(i, :) = z;
            newFit(i) = fz;
            archiveX = [archiveX; X(i, :)]; %#ok<AGROW>
            gain = fit(i) - fz;
            goodF = [goodF; F]; %#ok<AGROW>
            goodA = [goodA; A]; %#ok<AGROW>
            goodD = [goodD; gain]; %#ok<AGROW>
            if fz < BestValue
                BestValue = fz;
                Xbest = z;
            end
        end
        Conv(fe) = BestValue;
    end
    X = newX;
    fit = newFit;
    if fe < T
        [fit, order] = sort(fit, 'ascend');
        X = X(order, :);
        localCount = min(pCount, N);
        localCaustic = mean(X(1:localCount, :), 1);
        aperture = median(abs(X(1:localCount, :) - localCaustic), 1);
        aperture = max(aperture * sqrt(max(0, 1 - fe / max(1, T))), span / max(T, dim));
        if isempty(goodD)
            j = mod(fe, dim) + 1;
            bendSign = axisPhase(j);
        else
            coherentRays = (sum(goodD) ^ 2) / (sum(goodD .^ 2) + eps);
            [~, j] = max(aperture ./ span);
            if coherentRays >= sqrt(pCount)
                bendSign = sign(localCaustic(j) - Xbest(j));
                if bendSign == 0
                    bendSign = 1;
                end
            else
                j = mod(fe, dim) + 1;
                bendSign = 2 * (rand < 0.5) - 1;
            end
        end
        z = Xbest;
        z(j) = z(j) + bendSign * aperture(j);
        z = min(max(z, lb), ub);
        fz = Fun(z);
        fe = fe + 1;
        if fz < fit(1)
            X(1, :) = z;
            fit(1) = fz;
            BestValue = fz;
            Xbest = z;
            axisPhase(j) = bendSign;
        else
            axisPhase(j) = -bendSign;
        end
        Conv(fe) = BestValue;
    end
    if ~isempty(goodD)
        w = goodD / (sum(goodD) + eps);
        coherentRays = (sum(goodD) ^ 2) / (sum(goodD .^ 2) + eps);
        if coherentRays >= sqrt(pCount)
            memF(memPos) = sum(w .* goodF .^ 2) / (sum(w .* goodF) + eps);
        else
            memF(memPos) = sum(w .* goodF);
        end
        memA(memPos) = sum(w .* goodA .^ 2) / (sum(w .* goodA) + eps);
        memPos = memPos + 1;
        if memPos > H, memPos = 1; end
    else
        spreadState = median(std(X, 0, 1) ./ span);
        if spreadState > 1 / sqrt(dim)
            memA(memPos) = 1 / sqrt(2);
        else
            memA(memPos) = 1 / sqrt(dim);
        end
        memF(memPos) = median(memF);
        memPos = memPos + 1;
        if memPos > H, memPos = 1; end
    end
    planN = max(Nmin, round(N0 - (N0 - Nmin) * fe / max(1, T)));
    if N > planN
        [fit, order] = sort(fit, 'ascend');
        X = X(order, :);
        N = planN;
        X = X(1:N, :);
        fit = fit(1:N);
    end
    archiveCap = max(N, N0);
    if size(archiveX, 1) > archiveCap
        keep = randperm(size(archiveX, 1), archiveCap);
        archiveX = archiveX(keep, :);
    end
end
Conv(fe+1:end) = BestValue;
end

function X = vfpo_pi_init(N, dim, lb, ub)
cloudN = max(N, N * ceil(sqrt(N)));
cloud = rand(cloudN, dim);
try
    [~, centers] = kmeans(cloud, N, 'MaxIter', 20, 'Replicates', 1, 'Display', 'off');
catch
    centers = rand(N, dim);
end
X = lb + centers .* (ub - lb);
end

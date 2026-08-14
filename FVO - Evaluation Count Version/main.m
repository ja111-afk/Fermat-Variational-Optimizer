clear;
clc;
close all;
rng(1, 'twister');

populationSize = 100;
dimension = 30;
functionIndex = 1;
maxFEs = 1000 * dimension;
lowerBound = -100;
upperBound = 100;

objectiveFunction = @(x) cec17_func(x', functionIndex);

[bestValue, bestPosition, convergence] = FVO( ...
    populationSize, maxFEs, lowerBound, upperBound, ...
    dimension, objectiveFunction);

fprintf('CEC2017 F%d, D = %d\n', functionIndex, dimension);
fprintf('Best objective value: %.12g\n', bestValue);
fprintf('Objective-function evaluations: %d\n', numel(convergence));
disp('Best position:');
disp(bestPosition);

figure('Color', 'w');
semilogy(1:maxFEs, max(convergence, realmin), ...
    'LineWidth', 1.5, 'Color', [0.00, 0.55, 0.38]);
xlabel('Objective-function evaluations');
ylabel('Best-so-far objective value');
title(sprintf('FVO on CEC2017 F%d (D = %d)', functionIndex, dimension));
grid on;

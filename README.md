# Fermat Variational Optimizer (FVO)

The current MATLAB implementation in [FVO - Evaluation Count Version](FVO%20-%20Evaluation%20Count%20Version/)
was evaluated in the revised study, *Fermat Variational Optimizer: A
Physics-Inspired Metaheuristic for Real-World Three-Dimensional UAV Path Planning*.
It uses an objective evaluation budget.

    addpath('FVO - Evaluation Count Version');
    rng(1, 'twister');
    [bestValue, bestPosition, bestHistory] = FVO(100, 3000, -5, 5, 30, @(x) sum(x.^2));

Use a positive integer budget, a population of at least six, a positive
integer dimension, matching scalar or vector bounds, and a scalar objective.
The history records the best-so-far objective after each evaluation.
The study implementation uses k-means when available, with a random
initialization fallback. The existing CEC2017 example uses a Windows 64-bit
MATLAB MEX binary.

The [study data](study-data/) directory documents the accompanying results.
The iteration-count folder is a **historical implementation** from the
initial submission. Do not add both folders to the same MATLAB path, since
both define FVO. The [initial public release](https://github.com/ja111-afk/Fermat-Variational-Optimizer/tree/688c4198d479be3a8df94368daaece7594814126)
is preserved in the repository history.

See [license.txt](license.txt) for the code license.

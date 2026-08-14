# Fermat Variational Optimizer (FVO)

The Fermat Variational Optimizer (FVO) is a physics-inspired metaheuristic
derived from Fermat's principle. This package provides two self-contained
versions of FVO for different stopping conditions.

## Package Contents

- **FVO - Evaluation Count Version:** FVO using a fixed number of objective-function evaluations.
- **FVO - Iteration Count Version:** FVO using a fixed number of iterations.
- **license.txt:** License for the FVO source code and examples.

Each version contains FVO.m, main.m, cec17_func.mexw64, and the CEC2017
input_data directory. Use only one version directory on the MATLAB path at a
time because both versions contain a function named FVO.

## Evaluation Count Version

The evaluation-count version is intended for comparisons under an identical
objective-function evaluation budget. Its inputs are the population size,
maximum number of evaluations, lower and upper bounds, problem dimension, and
objective function. The convergence output records the best-so-far value after
each objective-function evaluation.

## Iteration Count Version

The iteration-count version uses a fixed maximum number of iterations. Its
inputs are the population size, maximum number of iterations, lower and upper
bounds, problem dimension, and objective function. The convergence output
records the best-so-far value after each iteration.

## Running the Example

Open either version directory in MATLAB and run main.m. The supplied example
uses CEC2017 F1 with a population size of 100 and a problem dimension of 30.
The evaluation-count version uses a budget of 1000 multiplied by the problem
dimension, whereas the iteration-count version uses 300 iterations. These
settings can be changed at the beginning of main.m.

The supplied cec17_func.mexw64 is compiled for 64-bit Windows MATLAB. The
CEC2017 interface and input data retain their original benchmark provenance
and are included only to make the examples directly reproducible.

## Citation

Please cite the associated FVO article when using this code.

## License

The FVO source code and examples are distributed under the BSD 3-Clause
License. See license.txt for details.

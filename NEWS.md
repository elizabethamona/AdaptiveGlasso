# AdaptiveGlasso 1.1.0

## New features and improvements

- Implemented internal K-fold cross-validation, removing the dependency on `CVglasso`.
- Added optional parallel cross-validation through the `cores` argument, with serial execution as the default.
- Limited the effective number of workers to the number of validation folds.
- Ensured consistent fold allocation across serial and parallel execution for a given seed.
- Preserved the adaptive estimation procedure and fixed-lambda functionality.

## Bug fixes

- Corrected validation fold allocation so that every observation is assigned to exactly one validation fold.
- Corrected fold allocation may change automatically selected lambda values and resulting estimates relative to version 1.0.0.

## Output and documentation

- Updated the `cv` component to return an internal list of cross-validation results, including validation fold indices, rather than a `CVglasso` object.
- Added automated tests for fold allocation, reproducibility, and serial-parallel equivalence.
- Updated package documentation and examples.


# AdaptiveGlasso 1.0.0

## Initial release

- Implements adaptive graphical lasso estimation for sparse precision-matrix and network estimation.
- Supports automatic selection of the regularization parameter by cross-validation using `CVglasso`.
- Supports user-supplied fixed values of `lambda`.
- Uses ridge stabilization of the sample covariance matrix.
- Constructs adaptive edge-specific weights and penalty matrices from an initial graphical lasso estimate.
- Provides fitted precision, covariance, adjacency, adaptive-weight, and adaptive-penalty matrices.
- Includes methods for printing fitted objects and extracting fitted matrices with `coef()`.
- Supports settings with \(n < p\), \(n = p\), and \(n > p\).
- Includes automated unit tests and documentation for CRAN release.

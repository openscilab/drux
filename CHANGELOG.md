# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](http://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](http://semver.org/spec/v2.0.0.html).

## [Unreleased]
### Added
- `DruxError` class
- `DruxValidationError` class
- `models` module
- Korsmeyer-Peppas-2 model
### Changed
- Model files moved to `drux/models`
- Test system modified
## [0.6] - 2026-11-16
### Added
- Quadratic model
- Cubic model
- Korsmeyer-Peppas-1 model
### Changed
- `Python 3.15` added to `test.yml`
- Build system modified
## [0.5] - 2026-10-14
### Added
- `CurveFit` class
- `CurveFit` class documentation
- `FitResult` class
### Changed
- `_model_function` method refactored
- `_model_function` method renamed to `model_function`
- Dependencies structure modified
## [0.4] - 2026-05-18
### Added
- Hopfenberg model
## [0.3] - 2025-12-08
### Added
- Weibull model
- Logo
- `__repr__` method for models
### Changed
- `Python 3.14` added to `test.yml`
## [0.2] - 2025-09-27
### Added
- Zero-order model
- First-order model
### Changed
- `README.md` modified
- Test system modified
- Release range bug in `time_for_release` fixed
- `matplotlib` import bug fixed
- `plot` method modified
## [0.1] - 2025-07-27
### Added
- Base model
- Higuchi model


[Unreleased]: https://github.com/openscilab/drux/compare/v0.6...dev
[0.6]: https://github.com/openscilab/drux/compare/v0.5...v0.6
[0.5]: https://github.com/openscilab/drux/compare/v0.4...v0.5
[0.4]: https://github.com/openscilab/drux/compare/v0.3...v0.4
[0.3]: https://github.com/openscilab/drux/compare/v0.2...v0.3
[0.2]: https://github.com/openscilab/drux/compare/v0.1...v0.2
[0.1]: https://github.com/openscilab/drux/compare/48548f0...v0.1
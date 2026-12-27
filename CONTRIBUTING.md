# Contributing

Thank you for your interest in EasyMolKit.

## Issues

Bug reports and feature requests are welcome in [GitHub Issues](https://github.com/ynoda714/EasyMolKit-matlab/issues). For a bug, please include:

- Steps to reproduce
- Expected and actual behavior
- MATLAB version and OS (or MATLAB Online)
- The output of `emk.setup.verify()`

Suggestions for papers to reproduce are also welcome as Issues.

## Pull requests

Pull requests are not accepted. The public repository is generated from a separate working repository, so changes made here would be overwritten. You are free to fork the project under the [MIT License](LICENSE).

## Running the tests

After the setup (see [docs/quickstart.md](docs/quickstart.md)), run the tests that do not need the network:

```matlab
addpath(genpath("src"));
addpath(genpath("tests"));
suite = testsuite("tests/unit");
suite = suite.selectIf(~matlab.unittest.selectors.HasTag("Network"));
results = run(suite);
```

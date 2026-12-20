# Contributing

Questions, bug reports, scientific discrepancies and proposed improvements are welcome through [GitHub Issues](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/issues). Please search existing issues first.

## Reporting problems and requesting support

Include the revision or release, operating system, C/C++/Fortran compiler versions, CMake version, build options, exact command and input conditions. Describe expected and observed behavior and attach relevant report or log excerpts. For scientific discrepancies, identify the model, parameter source, units, reference data, residuals and tolerances. A small reproducible case helps maintainers diagnose the problem.

## Pull requests

- Open an issue to discuss substantial changes, then fork the repository and create a focused branch.
- Explain the purpose and scientific or numerical impact of the change in the pull request. Link the issue and include reproduction commands and test results.
- Preserve original reference values, published data provenance, and upstream license notices. Explain any proposed reference or tolerance change with numerical evidence.
- Update the [user guide](docs/USAGE.md) and README when build, API or CLI behavior changes.

## Code style

Follow the project guidelines in [AGENTS.md](AGENTS.md). Use C++20, analytical derivatives in production, clear ownership and compiler warnings. Avoid undefined behavior, allocations in hot loops, needless copies and repeated computation. Prefer contiguous storage, pre-sized or reserved buffers, references for large read-only inputs, and value returns for natural results. Use `noexcept`, `constexpr` and inlining when appropriate. Keep error handling and logging out of hot paths, and briefly comment each new code block to explain its purpose. Numerical derivatives are appropriate for diagnostic comparisons. Keep simulation reports and trace logs self-descriptive and terminal progress concise.

## Required checks

Build a fresh Release configuration as described in [the user guide](docs/USAGE.md). Ensure new code is warning-clean under the project warning policy. Run the engineering and regression categories, the category partition check, and investigations affected by the change. Run the full CTest suite before submitting changes affecting the thermodynamic or solver core. Report every failing investigation, including existing discrepancies and evidence of whether the change affects them. New tests must have exactly one category and should exercise the affected behavior with documented acceptance criteria. Scientific tests must retain strict failure reporting.

Provide evidence in the pull request, including output of the relevant tests and any numerical comparison. The maintainers review the proposed changes and decide whether the evidence supports merging.

Project-owned contributions are distributed under the [BSD 3-Clause License](LICENSE). Third-party components retain their existing [notices and licenses](THIRD_PARTY_NOTICES.md).

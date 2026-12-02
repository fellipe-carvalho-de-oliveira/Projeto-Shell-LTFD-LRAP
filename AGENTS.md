# AGENTS.md — C++ Performance Guidelines (Codex)

## Objective
Write C++ with maximum performance (runtime + memory) while preserving correctness.
Optimize for: fewer allocations, fewer copies, cache locality, compiler inlining/opts.
Maintain minimum clarity to avoid bugs.

## Non-negotiables
- Correctness is mandatory.
- No UB. Compile with warnings enabled and address relevant ones.
- Do not introduce exceptions/RTTI/virtual dispatch in hot paths unless explicitly required.

## Hot path policy
- Identify hot paths (tight loops / frequently called functions).
- Hot paths must not perform dynamic allocation.
- Prefer contiguous layouts and linear access patterns.

## Allocations & ownership
- Avoid new/delete in hot paths.
- Prefer std::vector (contiguous) over list/forward_list unless justified.
- Avoid shared_ptr/unique_ptr inside hot loops unless ownership requires it.
- Reuse buffers; use reserve()/resize() when size is known or bounded.

## Parameters & returns
- Return by value for “natural results” (rely on RVO/NRVO/move elision).
- Use void only for side-effects (mutating state, I/O, logging, filling buffers).
- If using out-params, name them out_* and avoid aliasing with inputs unless documented.

### Passing rules
- Small trivials by value: (u)int*, float/double, bool, char, enums, size_t, pointers.
- Views by value: std::string_view, std::span<T>.
- Big/allocating objects:
  - read-only: const T&
  - mutable: T&
- If storing internally, prefer take-by-value + move into member.

## auto rules (no hidden copies)
- Default to auto for long/template-heavy types.
- If you do NOT want a copy: use auto& / const auto&.
- Use auto by value only if copy is intended or type is small/trivial.
- Prefer explicit types when part of the API contract (e.g., double for physical quantities)
  or to avoid narrowing/silent conversions.

## Loops
- Range-for:
  - read:  for (const auto& x : v)
  - write: for (auto& x : v)
  - by value only if required.
- In index-based loops, prefer `auto` for the counter when the type is implied by the loop bounds or container size.
- Reserve before push/emplace in loops when size is predictable.
- Prefer emplace_* when it avoids copies/moves of large objects.

## Errors & branches
- No exceptions for normal flow in hot paths.
- Prefer bool/enum class status for performance-critical paths.
- Use early returns; keep unpredictable branches minimal.

## Compiler optimization hints
- Use inline for small, hot functions (when beneficial).
- Use noexcept when true.
- Use constexpr/consteval when applicable.

## I/O & logging
- No std::endl; use '\n'.
- Logging must be optional and not executed in hot paths unless guarded by a flag.

### Runtime artifacts
- Simulation-style executables should write the main human-readable report to a timestamped output file such as `main_YYYY-MM-DD_HH-MM-SS.out`.
- Simulation-style executables should write the detailed execution trace to a timestamped log file such as `main_YYYY-MM-DD_HH-MM-SS.log`.
- The output report should be self-descriptive and organized, in this order, into:
  - `Case Description`
  - `Variable Guide`
  - `Results`
  - `Summary`
- The output summary should include the total execution time of the case at the end.
- The log file should also be self-descriptive and should contain:
  - `Case Description`
  - a log-specific `Variable Guide`
  - `Execution Trace`
- The log-specific variable guide must describe the tags and iteration variables that appear in the execution trace.

### Terminal output policy
- During long simulation runs, terminal output must stay minimal and operator-friendly.
- By default, print only:
  - a short case description
  - a simple progression of the points/cases being computed
  - fatal errors when they occur
- Do not print full solver traces to the terminal if they are already being written to the log file.
- If verbose third-party or loader output is not useful to the operator, silence it on the terminal and record only the relevant status in the output/log files.

## Commenting rule
- Every newly added code block must have a short explanatory comment immediately above it.
- The comment should explain the purpose of the block, not restate the syntax line by line.

## Derivative rule
- All production code must use analytical derivatives only.
- Numerical derivatives may be used only for diagnostics, validation, or temporary debugging, never as the basis of the final algorithm.

## Deliverable requirements (every code change)
- Must compile cleanly under the project's warning policy.
- If behavior/CLI/API changes, update documentation (README/USAGE).

## Final checklist (must be satisfied)
- [ ] Hot paths identified; no allocations inside them.
- [ ] reserve()/resize() used when size is predictable.
- [ ] No accidental copies in range-for / auto usage.
- [ ] Parameter passing follows rules (trivial by value, views by value, big by ref).
- [ ] No recomputation of non-trivial values reused multiple times.
- [ ] No std::endl; logging not in hot path (or guarded).
- [ ] No exceptions for normal flow in hot paths.
- [ ] inline/noexcept/constexpr applied when true.
- [ ] No virtual/RTTI in hot paths.
- [ ] Cache-friendly data layout prioritized.
- [ ] Out-params named out_*; no dangerous aliasing.
- [ ] Builds with -O3 (and optionally -march=native) without relying on UB.

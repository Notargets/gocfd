# Hierarchical and Incremental, Specific and Detailed Unit Testing Principles

## Core Testing Philosophy

Unit tests should validate correctness through systematic, progressive
verification that builds confidence from fundamental operations to complex
behaviors. Every test must serve the purpose of validating the intended
functionality of the target being tested.

## Governing rules (Luke, 2026-12-24)

These three rules come first. Where a line below seems to disagree, they win.

1. **Unit in nature and self-contained.** A unit test exercises one component on
   inputs it sets up itself. It does not run the solver program on a case, read
   the output of an earlier run, or depend on another test.
2. **No fact is established twice.** Each test establishes one fact that no other
   test establishes. Before adding a test, name the fault it would catch that
   every existing test would miss. If there is none, do not add it.
3. **Based on a mathematical validation principle.** Each test names the principle
   that fixes its expected value: a closed-form answer, an algebraic identity, a
   conservation law, an invariant, an order of convergence, or an independent
   evaluation of the same formula. For refused inputs, it is the stated domain on
   which the component is defined. The code's own earlier output is not a
   principle.

## 0. Purpose-Driven Testing

- **Validate intended functionality**: Every test must directly validate a
  specific aspect of the target's designed behavior
- **No superfluous tests**: If a test doesn't verify actual functionality,
  remove it

## 1. Hierarchical Testing

- **Start with fundamentals**: Test single operations first (one quadrature
  rule, one flux evaluation, one buffer copy)
- **Build systematically**: Complex scenarios should only be tested after their
  component parts are validated
- **Isolate failures quickly**: When a complex test fails, simpler tests should
  pinpoint the root cause
- **Example**: For a memory allocator, test single allocation → multiple
  allocations → allocations with alignment → allocations across partitions

## 2. Incremental Validation

- **Progressive complexity**: Add one dimension of complexity at a time
- **Only steps that can fail**: Add an intermediate case only where it can fail
  while the simpler cases pass
- **Combinatorial growth**: When testing multiple features, vary one at a time
  before combining
- **Example**: For distributed arrays, test 1 partition → 2 partitions →
  variable-sized partitions

## 3. Specific Property Testing

- **Testable assertions**: Every test should verify properties that have
  definite correct values
- **Invariants**: Identify and test properties that must always hold (e.g.,
  allocated size = requested size)
- **Arithmetic correctness**: When numbers are involved, the expected values
  must be derivable by arithmetic or analysis, independently of the code tested
- **Numerical principles**: Derivatives and quadrature are exact for polynomials
  up to their design degree; discrete conservation; free-stream preservation; the
  design order of convergence on a smooth exact solution
- **No arbitrary checks**: Don't test for values without a concrete reason why
  that value is correct
- **Example**: Total memory used = sum of partition sizes; offsets[i+1] -
  offsets[i] = partition[i] size

## 4. Detailed Coverage

- **Edge cases**: Empty inputs, single elements, boundary values
- **Error conditions**: Invalid inputs, resource exhaustion
- **Special configurations**: Test non-default settings and their interactions
- **Validation cases are not unit tests**: A flow case run through the program is
  a validation test (section 7), never part of the unit suite

## 5. Implementation Guidelines

- **Test independence**: Each test should set up its own state and not depend on
  test order
- **Clear test names**: Name should indicate what is being tested and expected
  outcome
- **Appropriate tolerances**: Use exact comparisons for discrete values. A
  floating-point tolerance comes from round-off or truncation error, is fixed
  before the test is run, and is never loosened to get a pass
- **Progressive test structure**: Order tests within a suite from basic to
  complex
- **Focused assertions**: Each test should validate one specific behavior or
  property

## 6. Error Diagnosis

- **Clear failure messages**: When a test fails, the output should indicate what
  was expected vs actual
- **Intermediate state validation**: Complex operations should check
  intermediate results
- **Minimal reproducible cases**: Complex test failures should be reducible to
  simpler failing tests

## 7. Validation tests are separate

- **Purpose**: A system or case validation establishes that a major system behaves
  as intended for its purpose. It is not a unit test, and passing unit tests do
  not replace it.
- **Kept apart**: Validation cases have their own suite. A test in the unit suite
  that runs a case is moved out of it.
- **When**: On release of a major artifact, such as a new baseline. Not at a
  commit, a merge, a restore or the end of a task.
- **One case for each major functionality**: Keep validation to the cases that
  demonstrate a major functionality, about one each: for example one for shock
  capturing and one for compressible Blasius skin friction.
- **Scope**: Choose a few points that span the regime, each for a stated reason.
  About five cover Mach 0.01 to 10; a sweep in small increments does not
  validate more. State the run count and GPU time before running.
- **A validation set that takes days is wrongly scoped.** Cut the points; do not
  start the run.

## Key Principle

**"Test the simplest thing that could possibly fail"** - Start with basic
functionality and systematically add complexity. Each test should have a clear
reason for existing based on a specific property or behavior that must be
verified.
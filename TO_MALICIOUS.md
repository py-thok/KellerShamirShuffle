# Roadmap to Malicious Security

This document records the intended design for extending the project from the
current semi-honest implementation to a malicious-secure implementation while
preserving the existing semi-honest entry points and behavior.

## Goal

The project should support both security models:

- `semi_honest`: the current behavior, kept as the default for existing tests
  and benchmarks.
- `malicious`: a stricter mode that changes primitive behavior, resource
  generation, verification, protocol execution, tests, and benchmarks.

The two modes must be runnable independently. Adding a malicious-secure path
must not silently change existing semi-honest protocol behavior.

## Core Design

Introduce an explicit security model enum:

```cpp
enum class security_model {
    semi_honest,
    malicious
};
```

`mpc_comm` should own the active security model:

```cpp
mpc_comm(env, world, security_model::semi_honest);
mpc_comm(env, world, security_model::malicious);
```

The default should remain `semi_honest` to preserve existing behavior.

`mpc_manifest` should also carry the selected security model, because malicious
mode changes random resources, communication, rounds, verification cost, and
prepare-time behavior. Manifest accounting and runtime execution must not
diverge.

## Primitive Layer

Keep the current public primitive APIs stable where possible:

- `share`
- `recon`
- `recon_for`
- `mul`
- `reduce`
- `prepare_rand`
- `prepare_rand_double`
- `prepare_rand_bit`
- `prepare_rand_sum`
- `prepare_rand_digit`

The old inverse-pair and selection-vector random resources are not part of the
current Keller target protocol path. They should stay removed unless a future
protocol reintroduces a concrete need for them with tests and malicious
verification.

Internally, each primitive should dispatch by `security_model`:

```cpp
if (security() == security_model::semi_honest) {
    share_semi_honest(...);
} else {
    share_malicious(...);
}
```

This allows existing semi-honest protocol code to keep compiling while the
malicious implementation is developed behind the same public interface.

Malicious mode must eventually provide:

- Verifiable sharing/opening for `share`, `recon`, and `recon_for`.
- Consistency checks for public openings and broadcasts.
- Verified multiplication and degree reduction for `mul` and `reduce`.
- Verified correlated randomness, especially Beaver triples.
- Verified generation for random bits, bounded digits, sum masks, and other
  prepared resources used by the target protocols.
- Deterministic abort behavior when verification fails.

The basic MPC primitives must remain linear in the number of parties. In
particular, multiplication must preserve `O(n)` offline complexity and `O(n)`
online complexity. A malicious-secure primitive implementation that relies on
`O(n^2)` party-to-party work is not acceptable for this project unless it is
explicitly isolated as a temporary experimental baseline and not used by the
main malicious protocol path.

## Protocol Layer

Do not silently redefine existing semi-honest protocol names as malicious.

The semi-honest entry points should continue to exist and behave as they do now.
Malicious variants should be explicit, either through separate protocol names:

```cpp
keller_based_our_shuffle(...)
keller_based_our_shuffle_malicious(...)
```

or through a benchmark/runtime flag:

```bash
--protocol keller_based_our_shuffle --security semi-honest
--protocol keller_based_our_shuffle --security malicious
```

The malicious shuffle path cannot rely only on malicious primitives. The current
linear online phase sends clear chain values:

```text
y_i = pi_i(z_i + y_{i-1})
```

In malicious mode, each party must be prevented from sending an arbitrary
incorrect `y_i`. The malicious protocol must therefore verify that each chain
step honestly applies the committed permutation to the correct input, or replace
the clear chain with a verifiable MPC subprotocol.

## Benchmark and Test Matrix

Benchmarks should be able to run both modes independently:

```bash
--security semi-honest
--security malicious
```

Tests should be separated by security model:

- Semi-honest correctness tests.
- Malicious correctness tests.
- Malicious negative tests where a party deviates and the protocol detects it.
- Manifest/resource accounting tests for both modes.

## Required Development Rule

Every feature must include its corresponding tests before it is considered
complete.

A feature is complete only when:

- The implementation is finished.
- Tests covering the feature are added or updated.
- The relevant test target passes.
- The implementation preserves the required asymptotic complexity, especially
  `O(n)` offline and online complexity for multiplication.
- The result is committed after passing tests.

This rule applies to primitive changes, protocol changes, manifest/resource
accounting changes, benchmark changes, and cheating-detection logic.

## Suggested Implementation Order

1. Add `security_model` to `mpc_comm` and `mpc_manifest`, defaulting to
   `semi_honest`.
2. Split existing primitive implementations into `*_semi_honest` helpers and
   add mode dispatch in the public API.
3. Implement malicious `share`, `recon`, and `recon_for` with verification.
4. Implement malicious `mul`, `reduce`, and verified Beaver triple generation.
5. Extend remaining random resource generators to malicious mode.
6. Add malicious permutation matrix verification where permutation resources are
   generated.
7. Implement malicious verification for the shuffle online chain.
8. Add benchmark support for `--security semi-honest` and `--security malicious`.
9. Add and run the full semi-honest and malicious test matrix.

The security flag is only a dispatch mechanism. The project should not claim
malicious security until the primitive layer, random-resource layer, and shuffle
online chain all detect malicious deviation.

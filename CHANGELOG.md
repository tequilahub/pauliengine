# Changelog

All notable changes to PauliEngine are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [1.0.0] - 2026-12-02

The first stable release. Highlights:

- Symmetry-adapted operator bases from arXiv:2604.16701: Pauli cycles and Pauli orbits,
  with products and commutators that never expand into Pauli strings.
- Arithmetic and inner products between all representations, and the Pauli
  decomposition of matrices.
- Sparse Pauli strings and sums for low-weight operators on many qubits, chosen
  automatically by the factories.
- PauliEngine's own polynomial coefficients instead of SymEngine: no C++ dependencies,
  and symbolic arithmetic runs in parallel like the numeric one.
- `QubitHamiltonian` is called `PauliStringSum` in Python; the old names remain as aliases.

### Upgrading from 0.1.x

Most code runs unchanged. These changes can affect existing code:

- Symbolic coefficients are polynomials only: division by symbols, non-integer or
  negative powers of symbols and functions such as `sin` raise `ValueError`.
  `conjugate(a)` is a symbol of its own (see "Conjugation flag" below).
- `pe.PauliString()` without a coefficient builds an unweighted string;
  `pe.PauliString("a")` is no longer a symbolic multiple of the identity, use
  `pe.PauliString("a", {})` for that.
- For low-weight operators on many qubits the factories return the sparse classes
  (`SparsePauliStringSumComplex`, ...). Check types with
  `isinstance(x, pe.PauliStringSum)` / `isinstance(x, pe.PauliString)`, which accept
  every weighted class, rather than with `type(x)`.
- `==` never raises and returns a `bool`; `PauliCycleSum` and `PauliOrbitSum` compare by
  value and are no longer hashable.
- The commutator of a complex and a symbolic Pauli string is a symbolic `PauliString`
  instead of a symbolic sum.
- Invalid input to `PauliCycle` and `PauliOrbit` raises `ValueError`; their `n_qubits`,
  `p`, `q` and `r` are read-only.
- C++: the member `data` of `QubitHamiltonian` is gone (use `terms()`, `term(i)`,
  `size()`); cycles and orbits are templates over the coefficient type; the Python class
  of the complex orbit sum in `_core` is `PauliOrbitSumComplex`. Source builds no longer
  use Conan.

### Removed

- **SymEngine, GMP and Conan are no longer needed.** Symbolic coefficients are now
  PauliEngine's own header-only polynomials (`include/pauliengine/Polynomial.h`,
  `pauliengine::symbolic::Expression`): sums of monomials in named symbols with
  `complex<double>` coefficients, always in canonical form. A source build only needs
  a C++20 compiler and CMake; `conanfile.txt`, `conan_profile` and the Conan steps in CI
  and the devcontainer are gone.

### Added

- **Own polynomial coefficients** (replacing SymEngine): `pe.Expression` parses texts
  such as `"2*a*b + 3"`, `"a**2 - b/4"`, `"2a"` or `"(1 + 2*I)*c"` and supports `+`, `-`,
  `*`, `**`, `==`, `diff`, `subs`, `conjugate`, `free_symbols`, `is_zero`, `is_number`
  and `complex(...)`. `str()` is read back exactly by the parser. Expressions share no
  state, so symbolic products, commutators, compaction, `diff`, `subs` and `dagger` now
  run in parallel with OpenMP like the complex ones.
  Products and commutators of symbolic Hamiltonians work on flat records (operator,
  monomial packed into 64 bits) -> complex number and share the parallel sort and merge
  of the complex path; they fall back to term-by-term polynomial arithmetic if the
  monomials of a product need more than 64 bits. Monomials are ordered
  lexicographically with the newest symbol most significant, constant term first.
- **Polynomials in `subs`**: `subs({"a": "b + 2*c", "x": 0.5})` puts in polynomials,
  given as text or as `Expression`, next to numbers, for expressions and every symbolic
  operator (strings, sums, sparse classes, cycles, orbit sums). All symbols are replaced
  at once (`{"a": "b", "b": "a"}` swaps them); a complex symbol's `conjugate(z)` gets the
  conjugated polynomial. C++: `substitute` takes a `std::unordered_map<std::string,
  Expression>` as well, and `Expression::prepare_subs` prepares it once for many
  coefficients.
- **Conjugation flag**: `dagger()`, `conjugate()` and conjugate-linear inner products
  turn a symbol `a` into `conjugate(a)`, a flag that `a` was conjugated; `subs({"a": v})`
  puts `conj(v)` (or the conjugated polynomial) in there, so the result is right whether
  the value put in later is real or complex. `diff("a")` differentiates `conjugate(a)`
  like `a`. `pe.set_symbol_real("a")` keeps `a` unchanged under conjugation (a Hermitian
  sum with real symbols equals its dagger), `pe.set_symbol_complex("a")` makes `a` and
  `conjugate(a)` independent for `diff` (Wirtinger derivatives); `pe.is_symbol_real` /
  `pe.is_symbol_complex` tell the declaration.
- **Sparse Pauli strings and Hamiltonians** for low-weight operators on many qubits:
  `SparsePauliStringComplex`/`Symbolic` and `SparsePauliStringSumComplex`/`Symbolic`
  store only the non-identity sites (4 bytes each) instead of bit vectors up to the
  highest qubit, so products and commutators cost O(weight) per pair of terms instead of
  O(n / 64). Products and squares add up equal operators in hash buckets on all threads,
  with results that do not depend on the number of threads; commutators visit only pairs
  that share a qubit; targeted commutators, `contains` and inner products join on the
  operator hash. The full Pauli string and Hamiltonian API is available (methods without
  a sparse algorithm, such as `to_matrix`, go through `to_dense()`).
  `pe.PauliString` and `pe.PauliStringSum` build them automatically when an operator
  spans at least 256 qubits and its strings are on average at most 1/256 of the span
  long, whatever the form of the input (including existing sums and OpenFermion
  operators). The span is counted in whole 64-bit words, so operators on the same number
  of words are decided alike, and a few heavy strings among many light ones do not make
  an operator dense. `pe.set_sparse_threshold` / `pe.get_sparse_threshold` change the rule.
  A sparse operand keeps the result of `+`, `-` and scaling sparse with every other
  operator, including cycles, orbits (expanded into sparse strings) and unweighted ones,
  unless the other operand has bit vectors and does not fit the rule. Products and
  commutators (also `square` and `**`) stay sparse while the result fits the rule: its
  mean weight is at most the sum of the mean weights of the factors (one less for a
  commutator, whose anti-commuting pairs share a qubit). This is decided before anything
  is computed and checked again afterwards; products that might not fit are formed with
  bit vectors from the start, converting the small operands instead of the large result.
  Conversions between the two forms write the flat storage directly and in parallel,
  without merging again.
  Every Python constructor that takes Pauli strings also takes sparse ones (sums from
  lists in any mix, `PauliCycle(n, base)`, `unweighted_pauliString(s)`,
  `unweighted_PauliStringSum(h)`). Sparse and bit-vector classes have the same methods
  (`square`, `anticommutes`, `from_hash`, `from_matrix` and `to_complex` now exist on
  both sides; only `to_dense`, `fits_sparse` and `sites` are sparse-only), and
  `isinstance(x, pe.PauliString)` / `isinstance(x, pe.PauliStringSum)` accept every
  weighted string or sum, complex or symbolic, sparse or not.
  C++: `SparsePauliString<Coeff>`, `SparsePauliStringSum<Coeff>`.
- `diff(symbol)` and `subs({name: value})` for `PauliCycleSymbolic`, `PauliCycleSumSymbolic`
  and `PauliOrbitSumSymbolic`, as for Pauli strings and Hamiltonians; terms of a sum that become
  zero are dropped.
- Pauli cycles, orbits and their sums take complex scalars (`c * 2j`, `1j * orbit`) and
  unary minus, like Pauli strings and Hamiltonians.
- Division by a number (`x / 2`, `x / 2j`) for every operator, and multiplication by a
  symbolic `Expression` on either side, which gives the symbolic class of the same kind
  (C++: `scaled_by(a, e)`). Unweighted strings and sets become weighted as with a numeric
  scale. Dividing by zero raises `ZeroDivisionError`.
- `inner_product` between two unweighted strings or sets, and `-unweighted_PauliStringSum`
  (every element times -1, still a set).
- **`PauliStringSum.targeted_commutator` with a Pauli string**: `h.targeted_commutator(x, target)`
  also takes a single Pauli string `x` (of the same coefficient type) as the other operand.
- **Symbolic coefficients for Pauli cycles and orbit sums**: `PauliCycleSymbolic`,
  `PauliCycleSumSymbolic` and `PauliOrbitSumSymbolic` next to the complex classes
  (`PauliCycleComplex`, `PauliCycleSumComplex`, `PauliOrbitSumComplex`).
  `pe.PauliCycle(4, "XZ", "a")` builds a symbolic cycle, `pe.PauliCycleSum` turns symbolic as soon
  as one cycle is, and `pe.PauliOrbitSum(n, [(orbit, "a"), ...])` or
  `pe.PauliOrbitSum(n, symbolic=True)` gives a symbolic orbit sum; `add` also takes a text
  such as `"a*b"`. `isinstance(x, pe.PauliCycle)` (and likewise for the sums) accepts both
  kinds. Products, commutators, sums, scaling, `targeted_commutator`, `contains` and inner
  products work as for complex coefficients; mixing complex and symbolic operands gives a
  symbolic result, also with Pauli strings and Hamiltonians. A `PauliOrbit` has no
  coefficient and its structure constants stay numeric. Zero checks of merged symbolic
  coefficients expand them first, so `x - x` is empty.
  C++: `PauliCycle<Coeff>`, `PauliCycleSum<Coeff>` and `PauliOrbitSum<Coeff>` are templates
  like `PauliString<Coeff>`; the Python name of the complex orbit sum class in `_core` is
  now `PauliOrbitSumComplex`.
- **Unweighted Pauli strings for Lie algebras**: `pe.PauliString` without a coefficient
  (`pe.PauliString("XIZ")`, `phase=1` for `i * P`) stores only the exponent `k` of the
  phase `i**k` as an exact integer modulo 4. `pe.PauliStringSum` of such strings is an
  ordered set with one phase per element, stable indices and a hash index; it is not a
  linear combination, so `A + A == A`. `commutator` omits the factor 2 for both. A scalar
  or a weighted factor gives a weighted result. Next to any weighted operator (Pauli
  strings, Hamiltonians, cycles and orbits) an unweighted string or set counts with
  coefficient `1.0 * i**phase` per element in `+`, `-`, `*`, `commutator` and
  `inner_product`, and the result follows the rules for the weighted operand. A set with
  a single unweighted string stays unweighted (`+` adds it, `*` and `commutator` act on
  every element); two unweighted strings have no sum.
- `pe.PauliString(coeff, "XIZ")` takes a dense string for complex and symbolic
  coefficients, which is much faster than a dict. Invalid operators in a text and a
  qubit given twice now raise `ValueError`.
- **Pauli cycles** (translation-invariant operators): `PauliCycle(n, base, coeff)`
  stands for `coeff * sum_k R^k P` over all `n` cyclic rotations of `P`; the base
  can be a dict, a dense string such as `"XIY"` or a `PauliString`.
  - `commutator` (Eq. 40) and the product `*` return a `PauliCycleSum`; only shifts at
    which the supports overlap are evaluated, so the commutator of bounded-weight
    cycles costs O(n / 64) per shift.
  - `targeted_commutator(other, target)` returns a single coefficient without
    building the full commutator.
  - `==` and `hash` are rotation-invariant and ignore the coefficient.
    `unify()` rewrites the base to a unique representative of its orbit, computed
    in O(n / 64 + w) for weight `w`.
  - `period()` returns the number of distinct rotations; `rotate(k)`,
    `rotations()` and `to_pauli_string_sum()` expand the cycle.
  - `get_hash()` / `from_hash(hash, coeff=1)`: invertible integer key, identical
    for all rotations.
- `PauliCycleSum`: a sum of cycles that always merges summands of the same orbit
  and drops zeros; `commutator`, `*`, `targeted_commutator`, `unify()`,
  `to_pauli_string_sum()`, `contains(cycle)` (returns the coefficient), `in` and
  `len`.
- **Pauli orbits** (permutation-invariant operators): `PauliOrbit(n, p, q, r)` is
  `B_{p,q,r} = (i / N_terms) * sum` of all Pauli strings with `p` X-, `q` Y- and
  `r` Z-sites.
  - `commutator` (Theorem 1) and the product `*` work on the contingency tables of the
    labels and never expand the strings; `targeted_commutator` (Corollary 5)
    returns a single structure constant and picks the cheaper of two exact
    routes.
  - `n_terms()`, `to_pauli_string_sum()` (refuses more than 2e7 strings),
    `get_hash()` / `from_hash(hash)`, `PauliOrbit.max_qubits` (170).
- `PauliOrbitSum(n)`: weighted sum of orbits with `add`, `contains` (returns the
  coefficient), `prune_zeros`, `commutator`, `*`, `targeted_commutator`,
  `to_pauli_string_sum()` and `len`.
- **Arithmetic between all representations**: `+`, `-`, `*` and `commutator`
  work for any pair of `PauliString`, `PauliStringSum`, `PauliCycle`,
  `PauliCycleSum`, `PauliOrbit` and `PauliOrbitSum`. Within the cycle and orbit
  families the result stays a `PauliCycleSum` / `PauliOrbitSum`; other
  combinations return a `PauliStringSum`, symbolic as soon as one operand is
  symbolic. In C++ these are overloaded operators and the free function
  `commutator(a, b)` (`Arithmetic.h`).
- Cycles and orbits can be scaled by an `int` or `float` on either side. A
  `PauliCycle`, `PauliCycleSum` or `PauliOrbitSum` keeps its type; a `PauliOrbit`,
  which has no coefficient of its own, becomes a `PauliOrbitSum`. Scaling a sum by
  0 gives the empty sum.
- **Inner products**: `a.inner_product(b)` and `pe.inner_product(a, b)` give the
  Hilbert-Schmidt inner product normalized so that Pauli strings are
  orthonormal, `Tr(a^dagger b) / 2^n` (Corollary 1, Lemma 1), for every pair of
  representations. Orbits are never expanded, so inner products with very large
  orbits are cheap.
- **Pauli decomposition**: `PauliStringSum.from_matrix(matrix, threshold=0.0)`
  turns any `2^n x 2^n` matrix (numpy array or list of rows) into a
  `PauliStringSumComplex` in O(4^n n), following Georges et al., New J. Phys.
  (2025). It is the inverse of `to_matrix(ignore_unused_qubits=False)`; in C++
  `pauli_decomposition` (`PauliDecomposition.h`).
- `targeted_commutator(other, target)` for `PauliString` and `PauliStringSum`:
  the coefficient of one target Pauli string in the commutator; for Hamiltonians
  as a hash join instead of the full O(|A| |B|) pair scan.
- Documentation: Sphinx site under `docs/` (user guide, Python and C++
  reference via Breathe/Doxygen); install the tools with the `docs` dependency
  group.

### Changed

- The `pe.PauliStringSum` factory reads its list once in C++ (`_terms_info`): the forms of
  the terms (strings with bit vectors, sparse or unweighted, `(coefficient, operators)` pairs,
  numeric or symbolic) and the extent that decides between sparse and bit vectors, instead
  of several loops in Python. It then hands the list straight to the matching constructor.
  For 100 000 Pauli strings with bit vectors this takes 7 instead of 93 ms; lists of tuples
  build in about half the time. Forms it does not read are handled in Python as before.
- **Symbolic sums are stored flat**, like complex ones: the operator words of all terms
  in one block and the polynomial coefficients in a vector, instead of one `PauliString`
  object per term. Sums, differences, scaling, compaction, `dagger`, `diff` and `subs`
  move words in bulk and run on several threads; products, commutators and squares write
  their results straight into that storage, also for strings beyond 512 qubits. With
  1000 terms on 1000 qubits (16 threads) a product takes 154 instead of 437 ms and a sum
  of two such products 260 instead of 1826 ms. Symbolic coefficients also take the
  parallel paths of sparse products, cycle products and cycle sums, which were serial
  for SymEngine. Results do not depend on the number of threads.
- **`QubitHamiltonian` is now `PauliStringSum` in Python**: the factory
  `pe.PauliStringSum`, the classes `PauliStringSumComplex` / `PauliStringSumSymbolic`,
  `unweighted_PauliStringSum`, the method `to_pauli_string_sum()` of cycles, orbits and
  unweighted sets, and the module `pauliengine.pauli_string_sum`. The old names
  (`pe.QubitHamiltonian`, `QubitHamiltonianComplex`, `to_qubit_hamiltonian()`,
  `pauliengine.qubit_hamiltonian`, ...) remain as aliases. The C++ class is still
  `QubitHamiltonian<Coeff>`.
- The commutator of a complex and a symbolic Pauli string is a symbolic `PauliString`, like
  their product, instead of a `QubitHamiltonianSymbolic`.
- `==` never raises: complex and symbolic Pauli strings and Hamiltonians compare by value,
  `PauliString ==` returns a `bool` instead of an `int`, and any other type compares unequal.
  `PauliCycleSum` and `PauliOrbitSum` compare by value instead of by identity and are no
  longer hashable.
- `numpy_scalar * unweighted_PauliStringSum` gives a `PauliStringSum` instead of a numpy array.
- `PauliOrbit.targeted_commutator` checks the Y column of the overlap table before its
  innermost loop, so heavy targets cost O(n^6) instead of O(n^7).
- **Symbolic coefficients are polynomials only.** Division by symbols, non-integer or
  negative powers of symbols and functions such as `sin` raise `ValueError` when parsed.
- `conjugate(a)` of a symbol is a symbol of its own, `conjugate(a)`, that `subs` and
  `diff` know about (see "Conjugation flag"); SymEngine kept an unevaluated function.
- Symbolic zero tests and comparisons need no expansion any more: polynomials are
  canonical, so equal coefficients are equal term by term.
- `pe.PauliString()`, `pe.PauliString("a")` and other calls without a coefficient no longer
  give a zero string or a symbolic multiple of the identity, see the Pauli strings above.
  Use `pe.PauliString("a", {})` for the latter.
- `PauliString` takes 80 instead of 104 bytes: `WordVec` stores its size and capacity
  as 32-bit integers, and the unused C++ member `is_zero` is gone (the Python property
  `is_zero` is unchanged). Writing the result of large products gets faster.
- Faster `QubitHamiltonian` compaction, sums and sparse commutators for complex
  coefficients on up to 512 qubits: pairs are computed without temporary Pauli
  strings, terms are sorted with a radix sort, and large inputs run through a parallel
  sample sort without a serial merge step. Coefficients of equal operators are added
  in input order, so results no longer depend on the thread count. (Products and most
  commutators now use the prefix-partitioned product described below.)
- `QubitHamiltonian` with complex coefficients stores its terms flat: one array of
  operator words (every term padded to the same width) and one of coefficients,
  instead of one `PauliString` per term. Products, commutators, sums, differences,
  scaling and compaction work on these arrays directly; beyond 512 qubits, sums and
  compaction sort an index instead of whole records. Commutators skip commuting pairs
  before forming the product. Symbolic Hamiltonians are stored as before.
  C++ only: the public member `data` is gone. Use `terms()` (all terms as Pauli
  strings; built on request for complex coefficients), `term(i)` and `size()`.
  The Python API is unchanged.
- Products, commutators and squares of complex `QubitHamiltonian`s use a
  prefix-partitioned product: since a product's operator is the XOR of its factors',
  pairs are partitioned by the leading bits of the operator they produce into
  cache-sized partitions already in result order, so no array of all `n1 * n2`
  products is sorted. Faster with one thread and especially with several.
  Commutators with few anti-commuting pairs keep a simple scan. Results do not depend
  on the number of threads.
- Much faster commutators of complex `QubitHamiltonian`s with local terms on many
  qubits (up to about 15x): only strings that share a qubit can anti-commute, so when
  few pairs share one, the scan tests only those, found through an index of the second
  operand by qubit. The pairs are tested in the same order, so results are unchanged.
- Commutators of complex `QubitHamiltonian`s with strings beyond 512 qubits and few
  anti-commuting pairs no longer reserve memory for all `n1 * n2` pairs, which made
  large ones fail; memory now follows the pairs found. Results are unchanged.
- Symbolic `QubitHamiltonian` squares, and products and commutators whose monomials do
  not fit the packed records, group pairs by operator first, so each pair costs one
  polynomial product and each operator one merged sum.
- `unweighted_QubitHamiltonian` products and commutators use the prefix-partitioned
  product with several threads; elements, order and phases are unchanged.
- Faster `PauliCycle` commutators and products, much faster for dense bases. Merging
  into a `PauliCycleSum` first compares a cheap rotation-invariant signature (numbers of
  X, Y, Z and of adjacent Pauli pairs) and unifies only cycles whose signatures
  collide; the overlapping shifts of dense bases are found in O(n), product cycles are
  not validated again, and the unified form is computed in one pass. Results, including
  the order of the summands, are unchanged.
- Much faster products and commutators of `PauliCycleSum`s whose bases act on few
  sites. They are formed on sorted site lists instead of words: a rotation cuts a list
  at one place, a product merges two lists, and the rotation class of a product comes
  straight from its gaps and Paulis. Classes are merged in flat tables, words are formed
  only for the summands of the result, and with complex coefficients the pairs and the
  merging run on several threads. The summands, their order and their coefficients are
  the same for any number of threads and unchanged; the base of every summand is now
  the unified representative of its cycle (as after `unify()`), which the merging finds
  anyway, so it is stored once and `unify()` has nothing left to do. Sums with dense
  bases take the previous route.
- Faster `PauliOrbit` commutators, products and targeted commutators, most for heavy
  labels. Output labels are collected in a flat per-thread table instead of a hash map,
  and the commutator skips whole innermost loops of commuting overlap tables. Results,
  including the order of the summands, are unchanged.
- C++ only: internal helpers (`WordVec`, the coefficient helpers, the flat term storage
  and the product algorithm) live in `include/pauliengine/detail/`; the public headers
  include them as before. `PauliCycleSum.h` and `PauliOrbitSum.h` now hold the member
  functions of their classes and can be included on their own.
- `h * h`, `h ** n` (`power`) and the new C++ method `square()` compute the square of a
  `QubitHamiltonian` from the pairs i <= j only: `P_i P_j` and `P_j P_i` are equal for
  commuting strings and cancel for anti-commuting ones, so
  `H^2 = (sum a_i^2) I + 2 sum_{i<j, commuting} a_i a_j P_i P_j`. About a quarter of the
  pairs of the general product remain. Anti-commuting pairs no longer leave rounding
  residues of order 1e-16, and the result is the same for any number of threads. The
  general path is taken when the two operands are different objects.
- No OpenMP region is opened for work below the threshold; even an inactive one
  costs microseconds with libgomp. `PAULIENGINE_OMP_THRESHOLD` now defaults to 4096
  with MSVC and 32768 with other compilers, counted in records for sorting and in
  pairs times words for forming products.
- Constructors no longer copy all terms through the return value of `compact()`.
- Constructing a `PauliCycle` or `PauliOrbit` validates its input: a base acting
  beyond `n_qubits`, `n_qubits < 1` (cycles), an invalid label or
  `n_qubits > 170` (orbits), and operations on mismatched `n_qubits` raise
  `ValueError`. `n_qubits`, `p`, `q` and `r` are read-only in Python.
- Python docstrings of `PauliString` and `QubitHamiltonian` were reviewed and
  corrected (for example `to_string`, `to_dictionary`, `simplify`, `conjugate`,
  and the constructors of the symbolic classes).

### Fixed

- `pe.PauliStringSum([(0.5, "XI"), ...])` with operators as text, and lists that mix
  `(coeff, operators)` tuples with Pauli strings, raised `TypeError` unless the sum
  became sparse.
- `PauliString.qubits()` returned 64 zeros (plus all indices 0..63 if qubit 0
  was occupied) instead of the qubits with a non-identity operator.
- `PauliString.key_openfermion()` prepended 64 invalid `('\x00', 0)` entries.
- `PauliString.is_zero` was always true; it now reports whether the coefficient
  is zero.
- The `__rmul__` overloads between complex and symbolic Pauli strings could never
  be called.
- Symbolic `QubitHamiltonian`s kept terms whose coefficient is zero only after
  expanding, for example `h - h` with the coefficient `2 + a`. Merged coefficients are
  now expanded before the zero test.

## [0.1.4] - 2026-09-30

### Added

- `QubitHamiltonian.contains(pauli_string)` returns the coefficient of a Pauli
  string in the Hamiltonian, or `0` if it does not occur. The coefficient of the
  query itself is ignored. Accepted formats, for both `QubitHamiltonianComplex`
  and `QubitHamiltonianSymbolic`:
  - a `PauliStringComplex` or `PauliStringSymbolic`
  - a dict `{qubit: "X"}`
  - an OpenFermion-style list `[("X", 0), ("Z", 2)]`
  - a dense string `"XIZ"` (character `i` acts on qubit `i`)
  - a sparse string `"X0 Z2"`

  Operator labels are case-insensitive; invalid labels raise `ValueError`.
- `PauliString.get_hash()` returns an invertible, coefficient-independent key of
  the operator part as a Python `int`: `sum_q p_q * 4**q` with `I=0, X=1, Y=2, Z=3`.
  Equal operators always share a key and distinct operators never collide, for
  any number of qubits.
- `PauliString.from_hash(hash, coeff=1)` rebuilds the Pauli string from such a
  key. Through the `pe.PauliString` factory the coefficient type selects the
  class (number → `PauliStringComplex`, string → `PauliStringSymbolic`), as in
  the constructor.
- `PauliStringComplex` and `PauliStringSymbolic` are now hashable (`__hash__`),
  so they can be used in sets and as dict keys. The hash is a fixed-size hash of
  the operator part; the coefficient is ignored. Note that `__eq__` still
  compares coefficients, so a dict lookup only matches a Pauli string with the
  same coefficient. Use `get_hash()` as key to look up by operator alone.

### Fixed

- `pip install .` now works with the Visual Studio (multi-config) CMake
  generator on Windows. Previously CMake also configured a Debug configuration,
  for which Conan provides no GMP/SymEngine libraries, and the build failed with
  `IMPORTED_LOCATION not set for imported target "CONAN_LIB::gmp_gmp_RELEASE"`.

## [0.1.3] - 2026-07-14

Starting point of this changelog; the release on PyPI at the time it was created.

### Fixed

- Deployment workflow for publishing to PyPI.

[Unreleased]: https://github.com/tequilahub/pauliengine/compare/v1.0.0...HEAD
[1.0.0]: https://github.com/tequilahub/pauliengine/compare/v0.1.4...v1.0.0
[0.1.4]: https://github.com/tequilahub/pauliengine/compare/v0.1.3...v0.1.4
[0.1.3]: https://github.com/tequilahub/pauliengine/compare/v0.1.2...v0.1.3

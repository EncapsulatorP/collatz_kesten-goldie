#!/usr/bin/env python3
"""
representation_screener.py
==========================

Minimal screens for representation-defined claims.

Implemented layers:
  1. Cobham-style base-change screen (heuristic structure comparison only)
  2. Walnut handoff file generation for first-order automatic predicates
  3. Reparametrization-invariance screen under digit relabelings
  4. Surrogate / shuffle nulls for score-based claims
  5. PSLQ with precision budgeting for constant recognition

This script is deliberately small. Exactness only starts once a claim can be
handed off to Walnut, or when a PSLQ relation remains stable across budgets.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import random
from dataclasses import asdict, dataclass
from fractions import Fraction
from pathlib import Path
from typing import Callable, Sequence

import mpmath as mp
import numpy as np
import sympy as sp

ALPHABET = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
BASIS_LIBRARY: dict[str, sp.Expr] = {
    "1": sp.Integer(1),
    "pi": sp.pi,
    "e": sp.E,
    "log2": sp.log(2),
    "sqrt2": sp.sqrt(2),
    "sqrt3": sp.sqrt(3),
    "phi": (sp.Integer(1) + sp.sqrt(5)) / 2,
    "catalan": sp.Catalan,
    "zeta3": sp.zeta(3),
    "eulergamma": sp.EulerGamma,
}


@dataclass
class BaseMetrics:
    base: int
    density: float
    lag1_autocorr: float
    spectral_peak_ratio: float
    kgram_complexity: float
    structure_score: float
    hit_count: int
    sample_size: int


@dataclass
class CobhamScreenResult:
    predicate: str
    reference_base: int
    comparison_bases: list[int]
    dropped_dependent_bases: list[int]
    status: str
    dissolve_ratio: float
    reference_structure_score: float
    median_comparison_structure_score: float | None
    comparison_to_reference_ratio: float | None
    per_base: list[BaseMetrics]
    note: str


@dataclass
class ReparamTrial:
    label: str
    truth_change_rate: float
    transformed_structure_score: float
    transformed_density: float


@dataclass
class ReparamResult:
    predicate: str
    base: int
    representation_defined: bool
    reference_structure_score: float
    median_truth_change_rate: float
    max_truth_change_rate: float
    trials: list[ReparamTrial]
    note: str


@dataclass
class NullTestResult:
    predicate: str
    base: int
    score: str
    mode: str
    observed_score: float
    null_mean: float
    null_std: float
    z_score: float | None
    empirical_p_ge: float
    n_surrogates: int
    note: str


@dataclass
class WalnutHandoff:
    name: str
    base: int
    formula: str
    script_path: str
    note: str


@dataclass
class PslqAttempt:
    precision: int
    maxcoeff: int
    relation: list[int] | None


@dataclass
class PslqResult:
    target: str
    basis: list[str]
    stable_relation: list[int] | None
    stable_expression: str | None
    verified_residual: str | None
    attempts: list[PslqAttempt]
    note: str


def parse_int_list(spec: str) -> list[int]:
    return [int(item.strip()) for item in spec.split(",") if item.strip()]


def emit_json(data: object, out_path: str) -> None:
    payload = json.dumps(data, indent=2)
    print(payload)
    if out_path:
        path = Path(out_path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(payload + "\n", encoding="utf-8")


def load_values(input_csv: str, limit: int) -> list[int]:
    if input_csv:
        values: list[int] = []
        with open(input_csv, newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            if "value" not in (reader.fieldnames or []):
                raise ValueError("input CSV must contain a 'value' column")
            for row in reader:
                values.append(int(row["value"]))
        if not values:
            raise ValueError("input CSV contains no values")
        return values
    if limit <= 0:
        raise ValueError("limit must be positive when no input CSV is provided")
    return list(range(1, limit + 1))


def digits_in_base(n: int, base: int) -> list[int]:
    if base < 2 or base > len(ALPHABET):
        raise ValueError(f"base must be in [2, {len(ALPHABET)}]")
    if n < 0:
        raise ValueError("negative values are not supported")
    if n == 0:
        return [0]
    digits: list[int] = []
    value = n
    while value:
        value, rem = divmod(value, base)
        digits.append(rem)
    return list(reversed(digits))


def digits_to_int(digits: Sequence[int], base: int) -> int:
    value = 0
    for digit in digits:
        value = value * base + int(digit)
    return value


def digit_string(n: int, base: int) -> str:
    return "".join(ALPHABET[digit] for digit in digits_in_base(n, base))


def parse_predicate(spec: str) -> tuple[Callable[[int, int], bool], bool]:
    if spec == "repdigit":
        return lambda n, base: len(set(digits_in_base(n, base))) == 1, True
    if spec == "repunit":
        return lambda n, base: set(digits_in_base(n, base)) == {1}, True
    if spec == "prime":
        return lambda n, base: bool(sp.isprime(n)), False
    if spec.startswith("contains:"):
        token = spec.split(":", 1)[1].upper()
        return lambda n, base: token in digit_string(n, base), True
    if spec.startswith("prefix:"):
        token = spec.split(":", 1)[1].upper()
        return lambda n, base: digit_string(n, base).startswith(token), True
    if spec.startswith("suffix:"):
        token = spec.split(":", 1)[1].upper()
        return lambda n, base: digit_string(n, base).endswith(token), True
    if spec.startswith("digit-sum-mod:"):
        _, modulus_s, residue_s = spec.split(":")
        modulus = int(modulus_s)
        residue = int(residue_s)
        return (
            lambda n, base: sum(digits_in_base(n, base)) % modulus == residue,
            True,
        )
    raise ValueError(
        "unknown predicate spec; supported: repdigit, repunit, prime, "
        "contains:TOKEN, prefix:TOKEN, suffix:TOKEN, digit-sum-mod:M:R"
    )


def indicator(values: Sequence[int], base: int, predicate: Callable[[int, int], bool]) -> np.ndarray:
    return np.fromiter((1 if predicate(value, base) else 0 for value in values), dtype=np.int8)


def lag1_autocorr(bits: np.ndarray) -> float:
    if len(bits) < 2:
        return 0.0
    x0 = bits[:-1].astype(float)
    x1 = bits[1:].astype(float)
    std0 = float(np.std(x0))
    std1 = float(np.std(x1))
    if std0 == 0.0 or std1 == 0.0:
        return 0.0
    return float(np.corrcoef(x0, x1)[0, 1])


def spectral_peak_ratio(bits: np.ndarray) -> float:
    if len(bits) < 4:
        return 0.0
    centered = bits.astype(float) - float(np.mean(bits))
    if np.allclose(centered, 0.0):
        return 0.0
    spectrum = np.abs(np.fft.rfft(centered))[1:]
    spectrum = spectrum[np.isfinite(spectrum)]
    if len(spectrum) == 0:
        return 0.0
    peak = float(np.max(spectrum))
    median = float(np.median(spectrum))
    if median <= 1e-12:
        return peak if peak > 0 else 0.0
    return peak / median


def kgram_complexity(bits: np.ndarray, k: int = 6) -> float:
    if len(bits) < k:
        return 0.0
    windows = {
        tuple(int(v) for v in bits[idx:idx + k])
        for idx in range(len(bits) - k + 1)
    }
    return float(len(windows) / (2 ** k))


def structure_score(bits: np.ndarray) -> float:
    peak = spectral_peak_ratio(bits)
    peak_term = math.log1p(min(peak, 1e12))
    ac_term = abs(lag1_autocorr(bits))
    complexity_term = 1.0 - kgram_complexity(bits)
    return float(peak_term + ac_term + complexity_term)


def summarize_indicator(bits: np.ndarray, base: int) -> BaseMetrics:
    return BaseMetrics(
        base=base,
        density=float(np.mean(bits)) if len(bits) else 0.0,
        lag1_autocorr=lag1_autocorr(bits),
        spectral_peak_ratio=spectral_peak_ratio(bits),
        kgram_complexity=kgram_complexity(bits),
        structure_score=structure_score(bits),
        hit_count=int(np.sum(bits)),
        sample_size=int(len(bits)),
    )


def multiplicatively_independent(a: int, b: int) -> bool:
    if a == b:
        return False
    fa = sp.factorint(a)
    fb = sp.factorint(b)
    keys = sorted(set(fa) | set(fb))
    ratio: Fraction | None = None
    for prime in keys:
        ea = fa.get(prime, 0)
        eb = fb.get(prime, 0)
        if ea == 0 and eb == 0:
            continue
        if ea == 0 or eb == 0:
            return True
        current = Fraction(ea, eb)
        if ratio is None:
            ratio = current
        elif current != ratio:
            return True
    return False


def run_cobham_screen(
    values: Sequence[int],
    predicate_spec: str,
    reference_base: int,
    bases: Sequence[int],
    dissolve_ratio: float,
) -> CobhamScreenResult:
    predicate, is_representation_level = parse_predicate(predicate_spec)
    if not is_representation_level:
        raise ValueError("Cobham screen is only meaningful for representation-level predicates")

    kept = [reference_base]
    dropped: list[int] = []
    for base in bases:
        if base == reference_base:
            continue
        if multiplicatively_independent(reference_base, base):
            kept.append(base)
        else:
            dropped.append(base)

    metrics = [summarize_indicator(indicator(values, base, predicate), base) for base in kept]
    ref_score = metrics[0].structure_score
    comp_scores = [row.structure_score for row in metrics[1:]]
    if ref_score < 0.75:
        status = "no-structure"
        ratio = None
        median_comp = float(np.median(comp_scores)) if comp_scores else None
    elif not comp_scores:
        status = "inconclusive"
        ratio = None
        median_comp = None
    else:
        median_comp = float(np.median(comp_scores))
        ratio = median_comp / max(ref_score, 1e-12)
        status = "dissolves" if ratio < dissolve_ratio else "persists"

    return CobhamScreenResult(
        predicate=predicate_spec,
        reference_base=reference_base,
        comparison_bases=[base for base in kept if base != reference_base],
        dropped_dependent_bases=dropped,
        status=status,
        dissolve_ratio=float(dissolve_ratio),
        reference_structure_score=float(ref_score),
        median_comparison_structure_score=median_comp,
        comparison_to_reference_ratio=ratio,
        per_base=metrics,
        note=(
            "Heuristic only. This compares simple indicator-sequence structure proxies "
            "across multiplicatively independent bases."
        ),
    )


def nonzero_cyclic_shift(base: int, shift: int) -> list[int]:
    mapping = [0]
    for digit in range(1, base):
        mapped = 1 + ((digit - 1 + shift) % (base - 1))
        mapping.append(mapped)
    return mapping


def random_nonzero_permutation(base: int, rng: random.Random) -> list[int]:
    digits = list(range(1, base))
    rng.shuffle(digits)
    return [0] + digits


def relabel_number(n: int, base: int, mapping: Sequence[int]) -> int:
    return digits_to_int([mapping[digit] for digit in digits_in_base(n, base)], base)


def run_reparametrization_screen(
    values: Sequence[int],
    predicate_spec: str,
    base: int,
    trials: int,
    seed: int,
) -> ReparamResult:
    predicate, is_representation_level = parse_predicate(predicate_spec)
    if not is_representation_level:
        raise ValueError(
            "Reparametrization screen is only meaningful for representation-level predicates"
        )

    original_bits = indicator(values, base, predicate)
    original_score = structure_score(original_bits)
    rng = random.Random(seed)

    mappings: list[tuple[str, list[int]]] = [
        ("cyclic_shift_1", nonzero_cyclic_shift(base, 1)),
        ("cyclic_shift_2", nonzero_cyclic_shift(base, 2 % max(base - 1, 1))),
    ]
    while len(mappings) < max(trials, 2):
        mappings.append((f"perm_{len(mappings) - 1}", random_nonzero_permutation(base, rng)))

    trial_rows: list[ReparamTrial] = []
    for label, mapping in mappings[:trials]:
        transformed_values = [relabel_number(value, base, mapping) for value in values]
        transformed_bits = indicator(transformed_values, base, predicate)
        trial_rows.append(
            ReparamTrial(
                label=label,
                truth_change_rate=float(np.mean(original_bits != transformed_bits)),
                transformed_structure_score=structure_score(transformed_bits),
                transformed_density=float(np.mean(transformed_bits)),
            )
        )

    change_rates = [row.truth_change_rate for row in trial_rows]
    return ReparamResult(
        predicate=predicate_spec,
        base=base,
        representation_defined=any(rate > 0.0 for rate in change_rates),
        reference_structure_score=float(original_score),
        median_truth_change_rate=float(np.median(change_rates)) if change_rates else 0.0,
        max_truth_change_rate=max(change_rates) if change_rates else 0.0,
        trials=trial_rows,
        note=(
            "This screen asks whether the predicate survives digit relabelings that "
            "preserve the base alphabet but not the digit names."
        ),
    )


def max_run_length(bits: np.ndarray) -> float:
    best = 0
    current = 0
    for bit in bits:
        if bit:
            current += 1
            best = max(best, current)
        else:
            current = 0
    return float(best)


def score_indicator(bits: np.ndarray, score_name: str) -> float:
    if score_name == "structure":
        return structure_score(bits)
    if score_name == "spectral":
        return float(math.log1p(spectral_peak_ratio(bits)))
    if score_name == "lag1":
        return float(abs(lag1_autocorr(bits)))
    if score_name == "max-run":
        return max_run_length(bits)
    raise ValueError("score must be one of: structure, spectral, lag1, max-run")


def permute_bits(bits: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    return rng.permutation(bits)


def block_shuffle_bits(bits: np.ndarray, block_size: int, rng: np.random.Generator) -> np.ndarray:
    if block_size <= 0:
        raise ValueError("block_size must be positive")
    blocks = [bits[idx:idx + block_size] for idx in range(0, len(bits), block_size)]
    order = rng.permutation(len(blocks))
    return np.concatenate([blocks[idx] for idx in order]) if blocks else bits.copy()


def circular_shift_bits(bits: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    if len(bits) == 0:
        return bits.copy()
    shift = int(rng.integers(0, len(bits)))
    return np.roll(bits, shift)


def run_surrogate_nulls(
    values: Sequence[int],
    predicate_spec: str,
    base: int,
    score_name: str,
    mode: str,
    n_surrogates: int,
    block_size: int,
    seed: int,
) -> NullTestResult:
    predicate, _ = parse_predicate(predicate_spec)
    bits = indicator(values, base, predicate)
    observed = score_indicator(bits, score_name)
    rng = np.random.default_rng(seed)
    null_scores: list[float] = []

    for _ in range(n_surrogates):
        if mode == "shuffle":
            surrogate = permute_bits(bits, rng)
        elif mode == "block":
            surrogate = block_shuffle_bits(bits, block_size, rng)
        elif mode == "cshift":
            surrogate = circular_shift_bits(bits, rng)
        else:
            raise ValueError("mode must be one of: shuffle, block, cshift")
        null_scores.append(score_indicator(surrogate, score_name))

    mean = float(np.mean(null_scores)) if null_scores else float("nan")
    std = float(np.std(null_scores)) if null_scores else float("nan")
    z_score = None if (not null_scores or std == 0.0) else float((observed - mean) / std)
    empirical_p = (
        (1 + sum(score >= observed for score in null_scores)) / (len(null_scores) + 1)
        if null_scores
        else float("nan")
    )

    return NullTestResult(
        predicate=predicate_spec,
        base=base,
        score=score_name,
        mode=mode,
        observed_score=float(observed),
        null_mean=mean,
        null_std=std,
        z_score=z_score,
        empirical_p_ge=float(empirical_p),
        n_surrogates=int(n_surrogates),
        note="Use this layer once arithmetic content blocks exact automatic methods.",
    )


def write_walnut_handoff(name: str, base: int, formula: str, outdir: str) -> WalnutHandoff:
    target_dir = Path(outdir)
    target_dir.mkdir(parents=True, exist_ok=True)
    script_path = target_dir / f"{name}.walnut.txt"
    script = f'eval {name} "?msd_{base} {formula}";\n'
    script_path.write_text(script, encoding="utf-8")
    return WalnutHandoff(
        name=name,
        base=base,
        formula=formula,
        script_path=str(script_path),
        note=(
            "This is a handoff file only. Exactness starts in Walnut once the "
            "predicate is expressible in first-order logic over the chosen base."
        ),
    )


def normalize_relation(relation: Sequence[int]) -> list[int]:
    coeffs = [int(value) for value in relation]
    nonzero = [abs(value) for value in coeffs if value]
    if not nonzero:
        return coeffs
    gcd = math.gcd(nonzero[0], nonzero[0])
    for value in nonzero[1:]:
        gcd = math.gcd(gcd, value)
    coeffs = [value // gcd for value in coeffs]
    for value in coeffs:
        if value < 0:
            coeffs = [-item for item in coeffs]
            break
        if value > 0:
            break
    return coeffs


def mp_value_from_expr(expr: sp.Expr, precision: int) -> mp.mpf:
    mp.mp.dps = precision
    return mp.mpf(str(sp.N(expr, precision)))


def run_pslq_budget(
    target: str,
    basis_names: Sequence[str],
    precisions: Sequence[int],
    maxcoeffs: Sequence[int],
) -> PslqResult:
    missing = [name for name in basis_names if name not in BASIS_LIBRARY]
    if missing:
        raise ValueError(f"unknown basis constant(s): {', '.join(missing)}")

    target_expr = sp.sympify(target, locals=BASIS_LIBRARY)
    attempts: list[PslqAttempt] = []
    last_relation: list[int] | None = None
    stable_relation: list[int] | None = None

    for idx, precision in enumerate(precisions):
        maxcoeff = maxcoeffs[min(idx, len(maxcoeffs) - 1)]
        mp.mp.dps = precision
        numbers = [mp_value_from_expr(target_expr, precision)]
        numbers.extend(mp_value_from_expr(BASIS_LIBRARY[name], precision) for name in basis_names)
        relation = mp.pslq(numbers, maxcoeff=maxcoeff)
        normalized = normalize_relation(relation) if relation else None
        attempts.append(PslqAttempt(precision=precision, maxcoeff=maxcoeff, relation=normalized))
        if normalized is not None and normalized == last_relation:
            stable_relation = normalized
            break
        last_relation = normalized

    expression = None
    residual = None
    if stable_relation is not None:
        terms = [f"{stable_relation[0]}*x"]
        for coeff, name in zip(stable_relation[1:], basis_names):
            if coeff:
                terms.append(f"{coeff}*{name}")
        expression = " + ".join(terms) + " = 0"

        verify_precision = max(precisions) + 40
        mp.mp.dps = verify_precision
        numbers = [mp_value_from_expr(target_expr, verify_precision)]
        numbers.extend(mp_value_from_expr(BASIS_LIBRARY[name], verify_precision) for name in basis_names)
        total = mp.mpf("0")
        for coeff, value in zip(stable_relation, numbers):
            total += coeff * value
        residual = mp.nstr(mp.fabs(total), 8)

    return PslqResult(
        target=target,
        basis=list(basis_names),
        stable_relation=stable_relation,
        stable_expression=expression,
        verified_residual=residual,
        attempts=attempts,
        note=(
            "Only stable repeated hits should be treated as serious. "
            "A one-budget PSLQ hit is not enough."
        ),
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Minimal screens for representation-defined claims")
    sub = parser.add_subparsers(dest="command", required=True)

    cobham = sub.add_parser("cobham", help="heuristic Cobham-style base-change screen")
    cobham.add_argument("--input-csv", type=str, default="")
    cobham.add_argument("--limit", type=int, default=50000)
    cobham.add_argument("--predicate", type=str, required=True)
    cobham.add_argument("--ref-base", type=int, default=10)
    cobham.add_argument("--bases", type=str, default="2,3,5,7,12")
    cobham.add_argument("--dissolve-ratio", type=float, default=0.67)
    cobham.add_argument("--out", type=str, default="")

    reparam = sub.add_parser("reparam", help="digit relabeling invariance screen")
    reparam.add_argument("--input-csv", type=str, default="")
    reparam.add_argument("--limit", type=int, default=50000)
    reparam.add_argument("--predicate", type=str, required=True)
    reparam.add_argument("--base", type=int, default=10)
    reparam.add_argument("--trials", type=int, default=12)
    reparam.add_argument("--seed", type=int, default=20260608)
    reparam.add_argument("--out", type=str, default="")

    nulls = sub.add_parser("nulls", help="surrogate / shuffle nulls")
    nulls.add_argument("--input-csv", type=str, default="")
    nulls.add_argument("--limit", type=int, default=200000)
    nulls.add_argument("--predicate", type=str, required=True)
    nulls.add_argument("--base", type=int, default=10)
    nulls.add_argument("--score", type=str, default="structure")
    nulls.add_argument("--mode", type=str, default="shuffle")
    nulls.add_argument("--n-surrogates", type=int, default=64)
    nulls.add_argument("--block-size", type=int, default=128)
    nulls.add_argument("--seed", type=int, default=20260608)
    nulls.add_argument("--out", type=str, default="")

    walnut = sub.add_parser("walnut", help="write a Walnut handoff file")
    walnut.add_argument("--name", type=str, required=True)
    walnut.add_argument("--base", type=int, required=True)
    walnut.add_argument("--formula", type=str, required=True)
    walnut.add_argument("--outdir", type=str, default="walnut_queries")
    walnut.add_argument("--out", type=str, default="")

    pslq = sub.add_parser("pslq", help="PSLQ with precision budgeting")
    pslq.add_argument("--target", type=str, required=True)
    pslq.add_argument("--basis", type=str, default="1,pi,e,log2,sqrt2")
    pslq.add_argument("--precisions", type=str, default="40,80,120,180")
    pslq.add_argument("--maxcoeffs", type=str, default="20,100,500,2000")
    pslq.add_argument("--out", type=str, default="")

    return parser


def main() -> None:
    args = build_parser().parse_args()

    if args.command == "cobham":
        values = load_values(args.input_csv, args.limit)
        result = run_cobham_screen(
            values=values,
            predicate_spec=args.predicate,
            reference_base=args.ref_base,
            bases=parse_int_list(args.bases),
            dissolve_ratio=args.dissolve_ratio,
        )
        emit_json(asdict(result), args.out)
        return

    if args.command == "reparam":
        values = load_values(args.input_csv, args.limit)
        result = run_reparametrization_screen(
            values=values,
            predicate_spec=args.predicate,
            base=args.base,
            trials=args.trials,
            seed=args.seed,
        )
        emit_json(asdict(result), args.out)
        return

    if args.command == "nulls":
        values = load_values(args.input_csv, args.limit)
        result = run_surrogate_nulls(
            values=values,
            predicate_spec=args.predicate,
            base=args.base,
            score_name=args.score,
            mode=args.mode,
            n_surrogates=args.n_surrogates,
            block_size=args.block_size,
            seed=args.seed,
        )
        emit_json(asdict(result), args.out)
        return

    if args.command == "walnut":
        result = write_walnut_handoff(
            name=args.name,
            base=args.base,
            formula=args.formula,
            outdir=args.outdir,
        )
        emit_json(asdict(result), args.out)
        return

    if args.command == "pslq":
        result = run_pslq_budget(
            target=args.target,
            basis_names=[item.strip() for item in args.basis.split(",") if item.strip()],
            precisions=parse_int_list(args.precisions),
            maxcoeffs=parse_int_list(args.maxcoeffs),
        )
        emit_json(asdict(result), args.out)
        return


if __name__ == "__main__":
    main()

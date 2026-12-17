"""Exact integer recurrences for finite sums of positively weighted powers."""
from dataclasses import dataclass
from collections.abc import Mapping, Sequence


def _validate(weights: Mapping[int, int]) -> None:
    if any(type(x) is not int or type(w) is not int or w <= 0 for x, w in weights.items()):
        raise ValueError("expected integer bases and strictly positive integer weights")


def moments(weights: Mapping[int, int], count: int) -> tuple[int, ...]:
    """Return M(0),...,M(count-1), with the convention 0**0 == 1."""
    _validate(weights)
    if type(count) is not int or count < 0:
        raise ValueError("count must be a nonnegative integer")
    total = [0] * count
    for base, weight in weights.items():
        v = weight
        for t in range(count):
            total[t] += v
            v *= base
    return tuple(total)


def recurrence(weights: Mapping[int, int]) -> tuple[int, ...]:
    """Coefficients a[h] of the minimal recurrence M(t+d)=sum(a[h]*M(t+h))."""
    _validate(weights)
    coefficients = [1]  # increasing powers of the monic characteristic
    for root in sorted(weights):
        out = [0] * (len(coefficients) + 1)
        for j, c in enumerate(coefficients):
            out[j] -= root * c
            out[j + 1] += c
        coefficients = out
    return tuple(-c for c in coefficients[:-1])


def _coefficients(coefficients: Sequence[int]) -> tuple[int, ...]:
    result = tuple(coefficients)
    if any(type(x) is not int for x in result):
        raise ValueError("expected integer recurrence coefficients")
    return result


def verifies(weights: Mapping[int, int], coefficients: Sequence[int]) -> bool:
    """Check all steps without generating moments, from the exact root criterion."""
    _validate(weights)
    a = _coefficients(coefficients)
    for root in weights:
        val = 1
        for c in reversed(a):
            val = val * root - c
        if val != 0:
            return False
    return True


@dataclass(frozen=True)
class Failure:
    step: int
    actual: int
    proposed: int


def first_failure(weights: Mapping[int, int], coefficients: Sequence[int]) -> Failure | None:
    """Return the first false equality, or None if the recurrence holds identically."""
    a = _coefficients(coefficients)
    d = len(a)
    v = moments(weights, 2 * d + 1)
    for t in range(d + 1):
        proposal = sum(c * v[t + h] for h, c in enumerate(a))
        if proposal != v[t + d]:
            return Failure(t, v[t + d], proposal)
    return None

# Positive Moment Recurrence

Compute the shortest exact constant-coefficient recurrence for a finite sum
of integer powers with positive integer weights. Negative and zero bases
work, and the input is a mapping from each distinct base to its
multiplicity or weight. Arithmetic uses only Python integers.

    >>> from positive_moment_recurrence import recurrence, verifies, first_failure, moments
    >>> w = {-1: 2, 2: 1}
    >>> moments(w, 5)
    (3, 0, 6, 6, 18)
    >>> recurrence(w)
    (2, 1)
    >>> verifies(w, (2, 1))
    True
    >>> first_failure(w, (2, 0))
    Failure(step=1, actual=6, proposed=0)

Coefficients are ordered from the oldest moment to the newest:
`M(t + d) = sum(a[h] * M(t + h) for h in range(d))`.
The characteristic polynomial is the product of `X - base` over the
distinct bases. Minimality, and the finite witness bound, follow because
if a proposed degree-`d` monic characteristic `R` satisfies the first
`d+1` recurrence equalities, their linear combination yields
`sum(weight[x] * R(x)**2 for x in weights) == 0`. Each weight is
positive, so every base must be a root. If the recurrence is wrong,
`first_failure` finds a failure in that finite window. Empty input has
the zero sequence and minimal recurrence order zero.

Requires Python 3.10 or later. Run `python -m unittest -q` and
`python -m doctest README.md positive_moment_recurrence.py`. MIT licensed.

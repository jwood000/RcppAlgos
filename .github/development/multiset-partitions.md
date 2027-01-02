# Why NextMultisetGenPart returns the next partition

Given a valid nonfinal row, [`NextMultisetGenPart`](../../src/NextPartition.cpp)
returns its immediate lexicographic successor and prepares the state for
the next call. The step increases the rightmost possible entry by one,
then makes the suffix as small as possible while keeping the sum fixed.

The key to reusing the pivot is that **on entry, no position to the right
of `p` can increase by one**. The entry at `p` itself may be blocked.

## State and assumptions

Work with the zero-based indices in `z`. Each level from 0 through
`N = lastElem` has a positive multiplicity `M[t]`. A legal row is
nondecreasing, has the prescribed width and sum, and respects every
multiplicity. Assume a width of at least two and a valid starting row.
The caller determines when to stop.

Write `r` for `rpsCnt`. For every level `t` we maintain

```text
r[t] = M[t] − number of occurrences of t in z
```

A level is full when `r[t] == 0`. Call a position with value `x`
*eligible* if `x < N` and `r[x + 1] > 0`. This tests availability.
Every occurrence of `x` has the same eligibility, so the rightmost
eligible position ends its run and can increase without breaking order.

| State | Meaning on entry |
| --- | --- |
| Pivot `p` | An upper bound on the positions eligible to increase |
| Boundary `b` | The rightmost position after index 0 that can decrease by one while preserving order and multiplicities, or 1 if none exists |
| Edge `e` | The rightmost position that can receive a unit from a later position, or 0 if none exists |

`PrepareMultisetPart` subtracts the starting row from a fresh copy of
the multiplicities. If the last value is below `N`, the next level is
unused, so the last position is eligible. Otherwise `GetPivotExtr` scans
left to an eligible position or index 0. Either way the pivot bound holds.
The boundary and edge scans are justified below.

## The pivot invariant

### Finding the exact pivot after the transfer

Let `v₀` denote the vertex before the balancing scan advances `v`.
Write `a` and `d` for the old values at `e` and `v₀`. A legal transfer
requires `d ≥ a + 2`.

```text
position      e       v₀
before        a       d
after         a + 1   d − 1
```

Returning the two old copies and consuming the two new ones preserves
the count invariant. At gap two, the middle level supplies both copies.

1. The transfer frees a copy of `d`. Both new values are strictly below
   `d`, so `v₀` can now increase from `d − 1` to `d`.
2. Every position to the right of `v₀` still has its old value, at least
   `d`. Increasing it would require a copy strictly above `d`. The transfer
   changed no such count.

Let `P` be the rightmost eligible position after the transfer and
`p_in` the stored pivot on entry. The first observation gives the lower
bound. The second, together with the entry invariant, gives the upper bound.

```text
v₀ ≤ P ≤ max(p_in, v₀)
```

Starting at the upper endpoint, `PivotDecrementPossible` skips exactly
the ineligible positions while `p > v₀`. The lower endpoint is eligible,
so the scan finds the same `P` as a search from the last column.

This argument applies even when `v₀ != b`. For example, use R values
`1:5`, frequencies `c(1,1,1,2,1)`, width 3 and target 10. Positions
in the table are zero-based.

| Row | Rightmost possible increase | Position |
| --- | --- | --- |
| (1, 4, 5) | 1 to 2 | 0 |
| (2, 3, 5) | 3 to 4 | 1 |
| (2, 4, 4) | 4 to 5 | 2 |

In the first step, `v₀ = 1` and `b = 2`. Decreasing 4 releases the copy
needed to increase 3. Updating the pivot only when the vertex reaches
the boundary would leave it at 0 and miss the new possibility at 1.

### Preserving the bound during balancing

At the start of each balancing move, `v < p` and `p` is the rightmost
eligible position. Let `x = z[v]` and `y = z[p]`. The move replaces
them by `x − 1` and `y + 1`.

Every position strictly to the right of `p` has value at least `y + 1`.
Another occurrence of `y` would have been eligible too. An increase to
the right therefore needs a copy at level `y + 2` or higher. The move
changes counts only at `x − 1, x, y, y + 1`, so the old `p` remains an
upper bound.

The forward scan for the next vertex cannot pass the old pivot. At
that position the new value is `y + 1`, the preceding entry is at most
`y`, and the move just freed a copy of `y`. The scan must stop there
or earlier.

The backward pivot scan passes only ineligible positions. If it stops
with `p > v`, it has found the exact pivot for the next move. If the
scans meet, balancing ends and the upper bound still holds. If no move
was possible in the first place, the initial exact pivot already gives
the bound. The final boundary and edge scans leave `z`, `r` and `p`
unchanged. This proves the entry invariant for the next call.

**An example where the distinction matters.** On levels 0 through 4
with multiplicities `(3,4,1,4,4)`, the step takes the following path.

```text
(0, 0, 3, 3)  →  (0, 1, 2, 3)  →  (0, 1, 1, 4)
```

The scans meet at index 3, where 4 is already maximal. The rightmost
eligible position is 2. The stored value `p = 3` is a valid upper bound.

## Why the boundary scan can start at p

A position after index 0 can decrease if its value exceeds its predecessor
and the level one below has a spare copy. For a gap larger than one,
the intervening level is absent from the row and therefore available.
This is the test behind the backward scan in `BndDecrementPossible`.

Setup scans backward from the last column. After balancing, the code
starts at `b = p` and first moves right. If it reaches the last column,
the remaining scan is identical to setup. Otherwise put `j = b + 1`
where the forward scan stopped. The value at `j` exceeds its predecessor
and both `z[j] − 1` and `z[j]` are full. The gap must be one, since a
larger gap would leave the intervening level available.

Every higher level must also be full. Suppose there were a first higher
level with a spare copy. The immediately preceding level would be full
and represented at or after `j`. That would give an eligible position
strictly to the right of `p`, contradicting the pivot invariant. Thus
no position from `j` onward can decrease. Scanning back from `b` gives
the same boundary as scanning from the end.

The pivot never retreats below `v₀ ≥ 1` during the step. The boundary
scan stops by index 1, so initializing `e = b − 1` is safe. The new
boundary depends only on the balanced row, remaining counts and pivot.
Any earlier adjustment to `b` would be overwritten by `b = p`.

## Why the edge is the rightmost possible first difference

Take any lexicographically larger legal row. Let `s` be the first
difference and `a` the old value there. Cancel common copies between
the two suffixes starting at `s`. Call the removed copies `D` and
the added copies `A`. They have the same size `k` and sum. The minimum
of `D` is `a`, every member of `A` exceeds `a`, and every added copy
is available in the old row. Put `H = max(D)`.

At least two added copies lie strictly between `a` and `H`. Otherwise
at least `k − 1` added copies would be at least `H`, giving a contradiction.

```text
sum(A) ≥ (k − 1)H + a + 1 > (k − 1)H + a ≥ sum(D)
```

Let `L` and `T` be the lowest and highest levels with spare copies in
that open interval. If they coincide, at least two copies are available
there. The levels `L − 1` and `T + 1` occur in the old suffix. Each is
an endpoint already present or an interior level that must be full by
the choice of `L` and `T`. Increase the last occurrence of `L − 1` and
decrease the first occurrence of `T + 1`. This gives a legal unit
transfer whose edge is at or after `s`.

Thus no larger row can first differ later than the rightmost legal
edge. To find it, we can test against the rightmost possible donor
`b`. Replacing an earlier legal donor by `b` can only widen the gap,
and `b` has a spare copy of its own lower level. At gap two both
destinations coincide and require two copies. At larger gaps the
destinations are distinct. These are the cases in `EdgeIncrementPossible`.
Scanning from the right selects the last occurrence of the winning value.

The scan stops unconditionally at index 0, which can be a legal edge
or the fallback. If no donor exists, `b = 1` and `z[1] − z[0] < 2`.
[`keepGoing`](../../src/BrutePartitionsCountMultiset.cpp) checks the
gap and available copies before advancing. Generation uses the requested
row count.

The vertex scan takes the first donor satisfying the copy requirements,
which it must find by `b` on a nonfinal row. It selects the first occurrence
of that value because the tests depend only on the value and the edge.
Increasing the latest possible edge by one gives the smallest greater
prefix through `e`.

## Why balancing makes the suffix minimal

Immediately after the first transfer, no position strictly between
`e` and `v₀` can decrease. A value equal to the new edge is blocked by
order. A larger value with a spare lower copy would already have been
an earlier donor. In the gap-two case that spare copy would be in
addition to the one just consumed by the edge. Neither released level,
`a` or `d`, supplies a legal new decrease there.

The forward scan therefore finds the first possible decrease, with
the last column as a stopping point. The pivot gives the last possible
increase whenever another move can occur. If the decrease lies strictly
before the increase, their destinations are distinct and the move
preserves order, counts and sum. No earlier blocked position can become
movable, since both released values are at least as large as its value.
Each move strictly decreases the suffix in lexicographic order. There
are finitely many suffixes, so the loop terminates.

Suppose a smaller legal suffix existed at termination with the same
fixed prefix. Cancel common copies again. Let `L` and `H` be the smallest
and largest added values after cancellation. Both have spare copies in
the current row, and `L` is below every removed value. Applying the same
sum argument as above with the two suffixes exchanged shows that at
least two removed copies lie strictly between `L` and `H`.

In the current suffix take the first position above `L` and the last
position below `H`. The two interior copies put the first position
strictly before the last. The first can decrease, since either it can
use the spare `L` or the level immediately below it is absent. The
fixed edge is at most `L`. The last can increase by the corresponding
argument using the spare `H`. This gives another balancing move, a
contradiction.

The smallest greater prefix together with its smallest feasible suffix
is the immediate lexicographic successor.

## Why the iterator resets the counts in one place

[`Partitions::SetPartValues`](../../src/PartitionsClass.cpp) copies
`myReps` immediately before `PrepareMultisetPart` subtracts the current
row. Construction, restart and scalar repositioning all enter this
branch after assigning `z`. The [native and GMP lookups](../../src/NthPartition.cpp)
use local copies of the original multiplicities. Sequential advancement
maintains the count invariant in place.

Distinct compositions reuse the vector for a different purpose and
[build their complement from scratch](../../src/CompositionsUtils.cpp).
The remaining partition steppers ignore the vector.

The proof assumes a valid starting row and a call only when a successor
exists. The [rank lookup checks](testing.md#multiset-partition-rank-lookups)
and [successor checks](testing.md#multiset-partition-pivot) document the
independent comparisons used to test those paths.

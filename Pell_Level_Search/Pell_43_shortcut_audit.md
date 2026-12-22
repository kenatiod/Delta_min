# Checking the large-quotient shortcut through Pell level 43

19 December 2026 · Review note for Ken Clements and Claude

## Conclusion and scope

For squarefree $D>1$ supported on the first 43 primes, the December 13
early return at a partial quotient at least $2^{63}$ cannot have lost
an odd Pell solution under the interval-44 cap. This covers the
interval-43 cap as a special case. The proof uses a finite integer
calculation. It does not require a full replay of D-levels 35–43.

This checks one specific possible omission in the December 13 source.
It assumes the standard continued-fraction recurrence was followed up to
that return. It does not verify job completion, machine execution or
unrelated search logic. Checking recorded hits alone cannot prove absence.
The result is an independent computational argument, not a Lean proof.

Write $P_i$ for the product of the first $i$ primes. Given the reported
execution of D-levels 1–43 with smoothness limit at least 191 and cap
through interval 44, the supplied hit file then gives

$$a(n)\ge 44\qquad(34\le n\le44).$$

In particular $a(43)>43$. The lower bound at 44 still allows equality.
D-level 44 (largest D-prime 193) is needed for the next coverage step.

## 1. What a lost hit would require

Let $H=2^{63}$ and let $X$ be the largest odd integer with
$X^2\le4P_{N+1}-3$. This is the exact bound for $x=2m+1$ when
$m(m+1)<P_{N+1}$. The two tested values are

| N | X | $\lfloor(2X-1)/H^2\rfloor$ |
|---:|---:|---:|
| 43 | 892103976880926098341719651433083340499 | 20 |
| 44 | 12521275997143921015896863508729026372891 | 294 |

Suppose a lost hit has $x^2-Dy^2=1$, $x$ odd, $y>0$, $x\le X$.
In the old source, the 192-bit branch loop tests the complete denominator
$Q$ for equality to 1 **before** computing the next quotient. Its GMP
division routine flags a quotient with more than 63 bits. At a flagged
step put $p/q$ for the convergent just before the large quotient $A$,
and $p'/q'$ for its predecessor (initially $1/0$). Then

$$Q\ge2,\qquad H\le A=\lfloor(a_0+R)/Q\rfloor\le a_0=\lfloor\sqrt D\rfloor,$$

where the complete quotient is $(\sqrt D+R)/Q$ with $R\le a_0$.
Thus $D\ge H^2$. The next convergent has numerator $Ap+p'\le x$.
Indeed the loop is still before the end of the first period, whose
final convergent solves norm $+1$ or $-1$. In the latter case squaring
that unit gives the fundamental positive-norm solution. Equivalently,
a solution of norm $+1$ is a convergent and cannot precede the first
$Q=1$. Hence $p\le x/H$.

The complete-quotient identity gives
$p=Rq+Qq'$ and $Dq=Rp+Qp'$. Consequently

$$\delta=p^2-Dq^2=Q(pq'-p'q)=\pm Q,\qquad K=|\delta|\ge2.$$

Also $|p-q\sqrt D|<1/(Hq)$, by the convergent error bound.
These identities follow by substituting the complete quotient in
$\sqrt D=(p\,t+p')/(q\,t+q')$ and using the unit determinant.

## 2. The small remainder divides D

The key observation is that

$$B=(p+q\sqrt D)^2(x-y\sqrt D)\in\mathbb Z[\sqrt D]$$

is a positive rational integer. In the first embedding, $q\sqrt D<p+1$
and $p\le x/H$, so

$$0<B=\frac{(p+q\sqrt D)^2}{x+y\sqrt D}<\frac{9X}{H^2}.$$

In the other embedding,

$$0<B'=(p-q\sqrt D)^2(x+y\sqrt D)<\frac{2X}{H^2q^2}.$$

Since $9X<H^3$, both are less than $H$. If the coefficient of
$\sqrt D$ were nonzero, their difference would have absolute value
at least $2\sqrt D\ge2H$. Thus $B=B'$ and the norm gives $B=K$.
In particular

$$Kq^2<2X/H^2,\qquad 2p^2=Kx+\delta=K(x\pm1).$$

Oddness of **the putative hit** $x$ now matters. It implies $K\mid p^2$,
so $K\mid Dq^2$. Coprimality of $p,q$ implies $\gcd(K,q)=1$, hence
$K\mid D$. Therefore $K$ is squarefree and 191-smooth. The argument
does not assume the fundamental coordinate is odd.

## 3. Exhausting the candidates

For each permitted $K$ and sign of $\delta$, every odd prime $\ell$
of $D/K$ satisfies $p^2\equiv\delta\pmod\ell$ with $\ell\nmid\delta$.
Retain the primes for which Euler's criterion gives +1 and allow 2
unconditionally if it is outside $K$. Multiply all retained primes by
$K$ to form the largest possible product. Recursively delete subsets
of the retained primes in increasing order, pruning only when the
product would fall below $H^2$. This includes every admissible $D$.
For every remaining product and every $q\ge1$ with
$Kq^2\le\lfloor(2X-1)/H^2\rfloor$, test whether $Dq^2+\delta$ is a square.

| Cap interval | Signed remainders reaching threshold | Product occurrences | Square tests | Squares |
|---:|---:|---:|---:|---:|
| 43 | 5 | 13 | 13 | 0 |
| 44 | 162 | 6,164,747 | 7,759,877 | 0 |

For interval 43 the signed remainders and product counts are
$-14:3,\ -13:2,\ +11:2,\ +13:3,\ +15:3$. All have $q=1$.
An independent implementation using direct square-residue tables
and two lists of subset products reproduced both rows.

## 4. Reproduction

Run with Python 3.9 or later, without optimization flags.

~~~sh
python3 verify_pell_43.py
python3 verify_pell_43.py pell_hits_1_43_cap44.csv.zip
~~~

The first invocation runs only the omission test. The second also
checks the supplied hashes, every row's arithmetic fields, distinct
starts, exact Pell index using continued fractions and the trace
recurrence, and the absence of a recorded level at most 43 in intervals
34–44. It does not check timestamps or compare against outside record tables.

The archive contains 272,702 distinct starts, including 36,995 at
D-level 43. Exactly 28 are prime-complete. Observed minimum levels
in intervals 34 and 35 are 63 and 77 respectively. There are no rows
in intervals 36–44. The two observed minima are upper bounds, not
certified exact values. The search uses different smoothness settings
across jobs, so absence above the common guarantee should not be
interpreted as an exclusion.


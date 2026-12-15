# What CMRSS should do with degrees that are not whole numbers

Claude wrote this memo for Jake on 2026-12-13. It ends with one decision.

## The question

The deck's rule gives degrees such as 1.01, 1.61, and 2.90. CMRSS 0.2.24
adds scores as whole numbers only when the degree is a whole number. For
every other degree it adds the scores as R's ordinary rounded numbers
(doubles) and counts two test statistics within 1e-9 of each other as equal.
Jake read that in the memo that reruns RIQITE's vignette and wrote: "I don't
like this. We need to think about this." The question is what CMRSS should
do instead.

## Why a degree that is not a whole number has no whole-number score

The polynomial score of rank r at degree $\zeta$ is
$(r/(n+1))^{\zeta-1} = r^{\zeta-1}/(n+1)^{\zeta-1}$. All ranks share the
denominator, so the test depends only on the numerators $r^{\zeta-1}$. With
$\zeta = 10$ the numerator of rank 60 is $60^9$, a whole number, and CMRSS
0.2.24 adds such numbers without rounding. With $\zeta = 1.01$ the numerator
is $60^{0.01} = 1.0418\ldots$, which no whole number of any size represents.
So for these degrees some rounding of each score cannot be avoided. What can
be avoided is rounding again in every sum, and a tolerance in every
comparison.

## How the 1e-9 rule goes wrong with the deck's degrees

### With every assignment listed

Take 60 units with outcomes 1 to 60, the units of ranks 11 and 60 treated,
and all 1770 assignments of two treated units. The hypothesis is that no
effect is above 0. The deck's rule gives seven degrees for 60 units. For this
example we can also get the count that comparing the real numbers gives,
because the score increases with the rank: an assignment of ranks r and 60 is
at least as large as the observed one exactly when r is at least 11, and the
other assignments are far from the observed statistic. The column "now" is
the number of assignments that CMRSS 0.2.24 counts as at least as large as
the observed one.

    degree    now   comparing real numbers
     1.010    915    915
     1.503    770    770
     2.472    480    480
     4.379    193    193
     8.128     82     82
    15.501     65     55
    29.500     59     49

At degree 15.501 the score of rank 11 is $(11/61)^{14.501} = 1.6 \times
10^{-11}$, below the tolerance of $10^{-9}$. So CMRSS counts the ten
assignments of rank 60 with one of ranks 1 to 10 as equal to the observed
one, and returns 65/1770 where the test gives 55/1770. This is the fault
that 0.2.24 corrected for Stephenson scores and for whole degrees:
statistics that differ are counted as equal.

The table uses 29.5 as its last degree and not 30, to show a high degree
that is not a whole number. With 60 units the rule's highest degree is 60/2
= 30, a whole number, and CMRSS 0.2.24 adds its scores without rounding and
returns 49/1770. But the function that computes the rule returns
30.000000000000007, which is not a whole number to R, so the vignette memo's
analyses did not get that benefit. A default in `cmrss()` has to pass 30
itself.

### With assignments drawn at random

With random assignments and many treated units, a null statistic inside the
tolerance is rare. I drew 100,000 assignments and took the 90th percentile
of the null statistics as the observed statistic. Then I counted the null
statistics in a window below it that is 100,000 times as wide as the
tolerance, and divided that count by 100,000. The result is the number of
null statistics that we should expect inside the tolerance.

    design                       degree 1.01   every other degree
    233 units, 164 treated       0.05          at most 0.001
    1,000 units, 500 treated     0.07          at most 0.001

An expected count of 0.05 is one in 20, and 0.07 is one in 14. So with
100,000 assignments, about one analysis in 14 to 20 has one null statistic
at degree 1.01 that the tolerance counts wrongly, and its p-value
at that degree is then too large by 1/100,000. Degree 1.01 is the worst
because its scores are all near 1. The statistic is then near the number of
treated units, the tolerance is 1e-9 times that, and the null statistics lie
close together.

The error is small. It is still an error that CMRSS chooses to make, and
with every assignment listed it is not small.

## Three things CMRSS could do

### Round each score once, to 52 binary digits, and add whole numbers

Every score is between 0 and 1. CMRSS would multiply each score by $2^{52}$
and round to the nearest whole number. Those whole numbers are below $2^{53}$,
so RIQITE's `as_whole()` takes them, and CMRSS then adds and compares them
with no rounding and no tolerance, by the code that 0.2.24 uses for whole
degrees.

The test is then the rank test whose scores are the polynomial scores
rounded to 52 binary digits, about 16 decimal digits. Any fixed set of
scores gives a rank test. The test also has a step that gives the lowest
ranks to the treated units that the hypothesis lets have any effect, and
that step needs only scores that do not decrease with the rank. Rounding
keeps the scores in that order. So each p-value is the p-value of a rank
test for the assignments used. It differs from the test that the paper
defines, with the scores $(r/(n+1))^{\zeta-1}$, by the rounding of each
score in its 16th digit.

I tried it on the example above:

    degree    now   scores rounded to 52 binary digits   comparing real numbers
     8.128     82     82                                   82
    15.501     65     55                                   55
    29.500     59     59                                   49

It corrects degree 15.501 and does not change degree 29.5. At degree 29.5
the score of rank 11 is $(11/61)^{28.5} = 6 \times 10^{-22}$, which is less
than half of $2^{-52}$ and rounds to 0, as do the scores of ranks 1 to 10.
So in the rounded test those assignments are equal to the observed one. The
scores of every rank are at least $2^{-52}$ up to degree 7.6 with 233 units,
6.2 with 1,000 units, and 4.1 with 104,000 units. Above those degrees the
lowest ranks get the score 0.

This needs no new function in RIQITE and about 15 lines in
`R/whole_sums.R`.

### Add the scores exactly as R stores them

A double is itself a fraction: a whole number divided by a power of 2. So
CMRSS could treat each score that R computes as the exact fraction it is,
put all scores over one power of 2, and add the numerators as whole numbers.
Nothing would be rounded after R computes the score, and a score of $6
\times 10^{-22}$ would stay different from 0. In the example this gives 55 at degree 15.501
and 49 at degree 29.5, the counts from comparing the real numbers. I
computed both with gmp, which can hold each double as the exact fraction it
is.

It needs one more function in RIQITE, to turn a double times a power of 2
into a whole number in pieces, because the numerators can have 300 digits.
I have not written or tested it.

### Keep ordinary numbers and make the tolerance as small as rounding allows

The tolerance would shrink from 1e-9 of the statistic to about the number of
treated units times 1e-16 of it. That removes most of the wrong counts with
random assignments, and in the example it gives 55 at degree 15.501. It
keeps a tolerance. It also leaves 59 at degree 29.5, because R stores 0.62
plus $6 \times 10^{-22}$ as 0.62, so the two sums are the same double.

## What none of these does

Each score is still R's rounding of a number such as $60^{0.01}$, correct to
about 16 digits. R computes it with the machine's power function, whose last
digit can differ between machines. So with degrees that are not whole
numbers, two machines could give different p-values when two statistics
differ by about 1e-16 of their size. With whole degrees that cannot happen.

Rounding the deck's degrees to whole numbers would avoid all of this, but
the low degrees cannot be rounded. The deck's rule lets the ratio of
$2\zeta - 1$ between two consecutive degrees be at most 2.24. From 1.01 the
next whole degree is 2, and $(2 \cdot 2 - 1)/(2 \cdot 1.01 - 1) = 2.94$.

## What I recommend

Round each score once to 52 binary digits and add whole numbers. It removes
the tolerance from every score that CMRSS builds, it uses functions that
exist and are tested, and the test it carries out can be stated in one
sentence. I would also have `cmrss()` pass the highest degree as n/2 itself,
so that a whole n/2 gets whole-number powers and its lowest ranks keep their
scores. The second way can follow later if the zero scores at high degrees
matter to you.

## The decision

For degrees that are not whole numbers, should CMRSS round each score to 52
binary digits and add whole numbers, add the scores exactly as R stores
them, or keep ordinary numbers with a smaller tolerance?

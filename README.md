# Counting distinct minimum-filtered arrays with sorted rows and columns

Research draft for FatManLean • 12 December 2026 • AI-assisted • unreviewed

This repository contains this note, two Python scripts for checking the results, and the license files.

## Result

Start with an n by 3 grid of zeros, ones and twos. Read each row left to right and each column top to bottom. Require the rows to be in nondecreasing lexicographic order from top to bottom and the columns to be in nondecreasing lexicographic order from left to right. Replace each cell simultaneously by the smallest entry in its clipped 3 by 3 neighborhood, including itself. Count each distinct resulting grid once.

**Theorem 1.** The empirical polynomial in [R. H. Hardin's OEIS A219212](https://oeis.org/A219212) is correct for every n ≥ 12. This threshold is sharp. At 11 the count is 80,116 and the polynomial gives 80,115.

For n = 1 through 11 the counts are

    6, 7, 37, 113, 345, 955, 2508, 6303, 15251, 35567, 80116.

For n ≥ 12 the answer is the sum of c[j] times binomial(n−12,j) for j = 0 through 16. In increasing order the c[j] are

    174791, 195694, 198859, 184269, 156223, 121426, 86621, 56532,
    33451, 17790, 8449, 3531, 1261, 370, 84, 13, 1.

This form needs integer arithmetic only. Theorem 2 below explains the degree for every fixed width and alphabet size.

## Proof of Theorem 1

The horizontal minima of a row r = (a,b,c) have outer entries h(r) = (min(a,b),min(b,c)). The middle is the minimum of those two. Taking vertical minima of these rows gives the required result, since the neighborhood is a rectangle. The middle remains determined by the outer entries because taking the minimum over rows commutes with taking the minimum of the two entries. Write ∧ for coordinatewise minimum.

Keep a triple (r,t,p). Here r is the last input row, t is the set of adjacent column pairs still equal throughout the prefix, and p is h(r) ∧ h(previous row), or h(r) for the first row. Start with all weakly increasing first rows, marking the equal adjacent pairs. For each next row s require s ≥ r lexicographically, and require s[i] ≤ s[i+1] on each pair in t. Remove from t the pairs that become strict, giving t'. These checks exactly implement both orders because only the first unequal position decides a lexicographic comparison.

Emit p ∧ h(s) and continue with (s,t',h(r) ∧ h(s)). At the end emit p. This accounts for both clipped boundaries, including the one-row case.

Different inputs can give the same output. For any prefix of emitted labels keep the **set** of all possible triples. For each possible next label take the union of all successors with that label. By induction this is exactly the set compatible with the extended prefix. Distinct next labels give disjoint output words even when their sets coincide. The final number of choices is the number of distinct p in the set.

Let A[i,j] count the different nonterminal labels taking set i to set j, and f[i] count its final choices. The start set has index 0. The count for n rows is coordinate 0 of v(n) = A^(n−1) f. The finite calculation in `proof.py` constructs 95 reachable sets and 351 labeled edges. Its crucial exact identity is

    (A − I)^17 A^11 f = 0.

To reproduce it, start with f, multiply by A eleven times, save this vector and its next seventeen iterates, then replace the list by successive forward differences seventeen times. Every one of the 95 remaining entries is zero. Multiplication by A preserves zero, so the seventeenth difference vanishes at every starting index ≥ 12. Newton's forward formula gives the coefficients above from the first coordinates of the successive difference lists. This proves the claim for arbitrarily large n. Comparing at n = 12 through 28 suffices to identify the printed degree-16 polynomial exactly.

### Separate verification

`independent.py` retains the two actual rows, computes full output rows by inspecting the clipped neighborhoods, and propagates counts forward. Its matrix has 113 states. It checks the printed polynomial using exact fractions for n = 12 through 141. By Cayley–Hamilton the counts are annihilated by the degree-113 characteristic polynomial in the forward shift. The polynomial values are annihilated by the seventeenth forward difference. The product is monic of degree 130 and annihilates the discrepancy. Thus 130 initial zeros suffice. The script also enumerates sorted grids directly through n = 5 and compares the two methods. Both scripts use the same mathematical interpretation of the problem.

## Theorem 2. Degree for every fixed width

Use q ≥ 2 symbols 0 through q−1 and width k ≥ 1 with the same sorting and neighborhood rules. Let H(r) be the full horizontal minimum row. List every possible input row in lexicographic order and let d count adjacent changes in H. The number of outputs is eventually a polynomial in n of degree **exactly d**, with leading coefficient **1/d!**.

**Polynomiality.** Fix the ordered list of distinct input rows used. There are finitely many choices. Column order depends only on this list because repeating a row preserves first differences. Merge consecutive equal H values. Each merged block has independently variable length bounded below by its number of distinct source rows. Every such length is attainable by adding repetitions. The number of merged blocks is at most d+1, since deleting entries cannot increase the number of changes.

Split each block length into cases 1, 2 or ≥ 3, respecting its lower bound. For a fixed case the vertical filter gives a fixed sequence of boundary symbols and, in each long block, a stretch of its own symbol of length equal to the block length minus two. A singleton contributes the minimum of its own symbol and its available neighbors. A block of length two contributes two boundary symbols. At a missing neighbor use the all-maximum row. Merge adjacent equal output symbols. For each resulting list of distinct consecutive symbols the run lengths are independently fixed or independently bounded below. Indeed each variable contributes to precisely one run, and sums of integer lower rays are lower rays.

Take the union over the finite cases, grouping by output symbol list. Intersections of these length constraints have the same form or are empty. A case with b free lengths and minimum total m contributes x^m/(1−x)^b to the ordinary generating function. Inclusion-exclusion now gives eventual polynomiality. For b ≥ 1 the coefficient at n ≥ m is binomial(n−m+b−1,b−1), and for b = 0 the term contributes only at n = m.

**Exact leading term.** A horizontal word is determined by the lengths assigned to the d+1 constant blocks in the complete H list, allowing zeros. This gives at most binomial(n+d,d) words. For the lower bound use every input row at least once. The full lexicographic listing has sorted columns, since for each adjacent pair its first unequal row has zero on the left and one on the right. Give each horizontal block length at least its original multiplicity plus four. All these lengths can be chosen independently subject to their sum.

After vertical filtering, each block retains an interior of at least three symbols. Here an interior excludes the first and last positions of a block. At the outer grid edges the first and last positions survive unchanged. Between consecutive distinct values u and v, the two boundary positions both become u ∧ v. If this equals one of u,v it extends that interior by two. Otherwise it is a separate run of length two. The runs of length at least three therefore identify the interiors in order. Subtract the known extensions and restore the boundary positions, one per incident internal boundary. Equivalently, if a long output run has length L, touches e internal boundaries in the fixed list, and absorbs both boundary symbols at h of them, its original length was L + e − 2h. This recovers all lengths uniquely. The lower bound for sufficiently large n is binomial(n−q^k−4(d+1)+d,d). Both bounds have leading term n^d/d!, proving the assertion.

**Evaluating d.** Write B = q(q−1)/2. Then

    k = 1     d = q−1
    k = 2     d = B + q−2
    k = 3     d = q B + q² − 2
    k ≥ 4     d = q^(k−2) B + q^(k−1) − (2q−1) q^(k−4) − 1.

For k ≥ 2 count lexicographic increments. Increments of the last digit change the last minimum exactly when that digit was below its predecessor, giving q^(k−2) B. If the last minimum does not change, the penultimate minimum cannot change either, since its window contains that final pair and at most one further fixed digit. There are q^(k−1)−1 remaining increments. If two or more trailing digits reset, the last minimum drops from q−1 to zero. When only the last resets, a positive old penultimate digit also forces a drop. If the penultimate digit was zero, the last two minima remain zero. For k = 2 this gives one unchanged transition. For k = 3 the remaining affected minimum stays zero exactly when the first digit is zero. For k ≥ 4 the only other affected minimum stays zero exactly when at least one of the two preceding digits is zero, giving (2q−1) q^(k−4) unchanged transitions. Width one is immediate.

For the ternary family [A219217](https://oeis.org/A219217), the degrees for widths 1 through 7 are 2, 4, 16, 48, 146, 440 and 1322. Theorem 2 gives no specific onset for the wider cases.

## Reproduction and prior work

Run these commands in the repository directory with Python 3.10 or newer and assertions enabled. No packages or network access are needed.

    python3 proof.py
    python3 independent.py

Keep the note and both scripts together. The first script reads the two lists of numbers in this note, checks the initial counts and all 17 Newton coefficients, and compares the resulting polynomial with the power coefficients transcribed in the second script. The second script computes its counts independently.

For optional comparison download [Hardin's table](https://oeis.org/A219212/b219212.txt) beside the scripts as b219212.txt. Both scripts matched all 210 entries in the copy checked on 12 December 2026. Its SHA-256 was 3ba8f20e82f10599996c065119d3acdddcdeb012a9551c9d9fef7246f701031a.

[GitHub issue 184173](https://github.com/lefttosolve2/open-math-agents/issues/184173) uses output-labeled sets of states for five related problems, including the two-column case. [PR 240827](https://github.com/lefttosolve2/open-math-agents/pull/240827) treats two columns by runs. The present calculation addresses three columns with all eight neighbors. The general degree argument is independent of the finite calculation. No priority or formal Lean verification is claimed.

## License

Everything in this repository, including the papers, notes, data and code, is licensed under [Apache License 2.0](LICENSE). Anyone may use, copy, modify and distribute it for any purpose under the terms of that license, with credit. Suggested attribution: FatManLean (2026), OEIS-A219212-Proof, https://github.com/FatManLean/OEIS-A219212-Proof, Apache 2.0.

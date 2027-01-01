# Optimal coalitions in average-distance hedonic games on the line are intervals

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

<!-- paper: add the Hexagon link here -->

In 2026 M. de la Haye, P. Lenzner, F. Soheil and M. Wunderlich asked how to divide people into groups if
everybody wants to be with others who are similar [1]. They conjectured that the best division into two groups
does not mix high and low: one group has the lower values and the other one the higher values. The paper in
this repository, [paper.tex](paper.tex), proves this for any number of groups.

## The question

Runners who prepare for a race form training groups, and there are coaches for at most k groups. Every runner
pays the average difference between their own time and the times of the others in the group. How should the
groups be formed so that all payments together are as small as possible?

An example with two groups. Five runners need 40, 41, 43, 50 and 52 minutes.

| Groups | Payments | Total |
| --- | --- | --- |
| 40 41 43 and 50 52 | 2, 1.5, 2.5 and 2, 2 | 10 |
| 40 41 and 43 50 52 | 1, 1 and 8, 4.5, 5.5 | 20 |
| 40 43 and 41 50 52 | 3, 3 and 10, 5.5, 6.5 | 28 |

There are two versions of the game. In one of them a runner who is alone in a group pays nothing, in the other
one nobody may be alone.

The answer looks obvious, but small changes of the question make it false:

- If the groups must have 4 and 5 members, the best groups for 1 1 2 2 2 2 2 3 3 are 1 1 3 3 and 2 2 2 2 2 [1].
- If everybody pays the sum of the differences instead of the average, the best two groups for 0 1 1 1 2 are
  0 2 and 1 1 1.

## The answer

For every row of numbers and every k, some best division cuts the sorted row into stretches, and it keeps equal
numbers together. If all numbers are different, every best division is of this kind. Both versions of the game
behave like this. So one does not have to try all divisions, and a short computation finds the best one. The
paper gives a method that needs about n log n + kn steps for n numbers.

## The idea of the proof

Take any division into two groups A and B and walk along the sorted row from left to right. At every point note
which part of A and which part of B is already behind you. As long as the first part is larger, or as long as
the second part is larger, you are in one run. Every run tells where to cut the row and how much this cut
counts. The average of these cuts is never more expensive than the division into A and B, whatever the
distances between the numbers are. So one of the cuts is at least as good.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes about ten seconds. The last line has to be
CONFIRMED. The functions `group_cost`, `divisions` and `is_sorted` at the top of the program are the definitions
above and nothing else. The program goes through more than two thousand rows of up to 8 numbers and compares all
divisions into groups. It also tests the weights from the proof and the examples. To see the three best divisions
into two groups for a row of your own:

    python3 -c "from verify import *; print(*two_groups([40, 41, 43, 50, 52], lambda g: group_cost(g, 0) / SCALE)[:3], sep='\n')"

The second program shares no code with the first one, uses other methods and larger cases, and also takes about
ten seconds:

    python3 second_check.py

They only cover small cases. That the statement holds for every
row of numbers rests on the proof, which does not use them.

## What stays open

- Everybody pays the average of a power of the differences, for example of their cubes. For powers below 1 the
  statement is false. For powers above 1 no example is known in which every best division mixes high and low.
  For squares there is none, by a theorem of Boros and Hwang from 1996 [6]. But if nobody may be alone, equal
  numbers sometimes have to be separated: for 0 1 1 2 and a power above 1 the best two groups are 0 1 and 1 2.
- The people sit in a tree instead of on a line. Two million random examples agree with the natural guess.
- Points in the plane. There the best groups can lie inside each other, and it is not known how to find them
  quickly.

## Earlier work

- De la Haye, Lenzner, Soheil and Wunderlich [1] asked the question. They proved it for some types of divisions
  and saw that the case of two groups is enough. The version in which a lone runner pays nothing was introduced
  by Milchtaich and Winter [2].
- If the squares of the distances to the mean of the group are added up, the statement is a theorem of Fisher
  from 1958 [3]. If everybody pays the sum of the differences, the best groups are nested, as Boros and Hammer
  proved in 1989 [4].
- If everybody also counts the difference to themselves, which is 0, the question is the one of clustering by
  energy distance. For two groups on a line França, Rizzo and Vogelstein [5] look for the best cut. The paper
  shows that no other division is better.

How the work was made is stated in the Acknowledgments of the paper.

1. M. de la Haye, P. Lenzner, F. Soheil and M. Wunderlich, [Metric hedonic games on the
   line](https://arxiv.org/abs/2602.05888v2), *AAMAS 2026*.
2. I. Milchtaich and E. Winter, [Stability and segregation in group
   formation](https://doi.org/10.1006/game.2001.0878), *Games and Economic Behavior* 38 (2002), 318-346.
3. W. D. Fisher, [On grouping for maximum homogeneity](https://doi.org/10.1080/01621459.1958.10501479), *Journal
   of the American Statistical Association* 53 (1958), 789-798.
4. E. Boros and P. L. Hammer, [On clustering problems with connected optima in Euclidean
   spaces](https://doi.org/10.1016/0012-365X(89)90080-0), *Discrete Mathematics* 75 (1989), 81-88.
5. G. França, M. L. Rizzo and J. T. Vogelstein, [Kernel k-groups via Hartigan's
   method](https://arxiv.org/abs/1710.09859), *IEEE Transactions on Pattern Analysis and Machine Intelligence* 43
   (2021), 4411-4425.
6. E. Boros and F. K. Hwang, Optimality of nested partitions and its application to cluster analysis, *SIAM Journal
   on Optimization* 6 (1996), 1153-1162.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.

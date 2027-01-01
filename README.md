# The absorption time of a card shuffling process of Lewis and Rai

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2701.00420](https://hexagonmath.org/2701.00420).

J. B. Lewis and M. Rai studied a simple way to move red and black cards around that always ends with a deck in
which the colors alternate [1]. They conjectured how many moves this takes at most on average. The paper in this
repository, [paper.tex](paper.tex), proves the conjecture and finds the exact constant.

## The process

Take a deck of n red and n black cards. In every move, compare the top card and the bottom card.

- If they have different colors, put the top card at the bottom.
- If they have the same color, take the top card out and put it back at a random place. All 2n places are
  equally likely.

Here is a possible course with three red cards (0) and three black cards (1). The top card comes first.

| Deck | Next move |
| --- | --- |
| 000111 | the two ends differ: the top card goes to the bottom |
| 001110 | the two ends are equal: the top card becomes the 5th card |
| 011100 | the two ends are equal: the top card becomes the 3rd card |
| 110100 | the two ends differ |
| 101001 | the two ends are equal: the top card becomes the 4th card |
| 010101 | the colors alternate, and from now on they always will |

## The question and the answer

How many moves does it take on average until the colors alternate, if you begin with the worst deck? Lewis and
Rai proved that the number is at least about n^2 and at most about 2 n^2 log n, and they conjectured that it is at
most C n^2 for large n, with a constant C of at most 2.

This is true. For large n the worst deck needs about

    (pi^2/6) n^2 = 1.645 n^2

moves on average, and no smaller constant is right. A well shuffled deck needs just as many, up to smaller terms.
For a deck of 52 cards (n = 26) the paper says that the average for the worst deck lies between 907 and 1504. In
a simulation it is about 1200.

## The idea of the proof

Put the deck on a circle, so that the top card follows the bottom card. What is wrong with a deck are the pairs
of neighbors with the same color. If k of these pairs are red, then k of them are black.

Moving the top card to the bottom does not change the circle. Only the cut between top and bottom moves on by one
card, so all pairs come one step closer to the cut. When a pair arrives at the cut, the two ends of the deck are
equal. Then the top card goes to a random place, and a new pair arises there. If the card lands between two cards of
the other color, there is no new pair, and one pair of each color is gone. The chance for this is k/(2n).

So it takes about 2n/k random insertions to get from k to k - 1. Each of them moves one pair away from the cut by
about n steps, and every ordinary move brings all 2k pairs one step closer. This makes n/(2k) ordinary moves for
every insertion, and n^2/k^2 moves in all. The sum over k = 1, 2, 3, ... is

    n^2 (1 + 1/4 + 1/9 + 1/16 + ...) = (pi^2/6) n^2.

## More results

- For every deck the paper gives a lower and an upper bound that differ only by a multiple of n log n. The main
  term depends only on the number of red pairs in the deck.
- The number of moves varies a lot. For the worst decks its standard deviation is about 1.04 n^2, and the paper
  finds the limit of its distribution.
- With one more black card than red cards it takes only about n^2 moves on average, also from the worst deck, until
  no two red cards are neighbors on the circle. The paper has bounds for any numbers of red and black cards. Lewis
  and Rai had asked for them.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes a few seconds. The last line has to be
CONFIRMED. The program knows only the rule of the process. For every deck with up to 6 cards of each color it
computes the average number of moves exactly, with fractions, and compares it with the bounds of the paper. It
also tests the steps of the proof on all decks with up to 12 cards.

    python3 second_check.py

This takes less than a minute. It shares no code with the first program, finds the averages for up to 8 cards of
each color in another way, and plays the process many times with up to 200 cards.

The programs only cover small decks. That the statement holds for every n rests on the proof, which does not use
them.

## Earlier work

- Lewis and Rai [1] introduced the process and made the conjecture. They showed that the number of red pairs never
  goes up, that a random insertion lowers it with chance k/(2n), and that there are 2n (1 + 1/2 + ... + 1/K) random
  insertions on average if the deck has K red pairs at the beginning. They found an exact formula for K = 1.
- The work was done with the preprint of [1]. The conjecture is unchanged in the journal version (Conjecture 6.1, page
  628), which Joel Brewster Lewis kindly sent later.
- The limit of the distribution is a law that P. Biane, J. Pitman and M. Yor describe in [2].

How the work was made is stated in the Acknowledgments of the paper.

## What stays open

- What is the next term after (pi^2/6) n^2? Simulations suggest (2/3) n log n.
- Which deck is the worst one? For n = 2 to 8 it has all black cards in one block, with i red cards above them and
  n - i below (for n = 3 two such decks tie). For n = 8 there are four red cards on each side.

## References

1. J. B. Lewis and M. Rai, [An absorbing version of the top-to-random
   shuffle](https://doi.org/10.2140/involve.2024.17.603), *Involve* 17 (2024), no. 4, 603-632. Preprint: [A random
   card shuffling process](https://arxiv.org/abs/2206.04614), June 2022, Conjecture 6.1.
2. P. Biane, J. Pitman and M. Yor, [Probability laws related to the Jacobi theta and Riemann zeta functions, and
   Brownian excursions](https://arxiv.org/abs/math/9912170), *Bulletin of the American Mathematical Society* 38
   (2001), 435-465.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.

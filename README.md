# PC-90976 — Two longitudinal moments resolve a thinner moving nuclear skin

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Proof](submission/proof.pdf) · [Source](submission/proof.md) · [Work and checks](log.md) · [Selected timestamped actions](trace/actions.jsonl)

At $d=n^{-2}$ and tolerance $(n!)^{-2}$ we prove
$$
                c n^{-7/2}\le R_n\le C n^{-3}\log n .
$$
The ambiguity equals one throughout the range of widths up to the lower bound. The upper bound gives a power improvement over either experiment alone, using the single-channel comparison in [the proposal](https://github.com/DelicateNorman/jet-skin/blob/a5fcfa2f25b7ced58d4519f4824e3183cdd79776/proof.md). Whether the exponent has a limit, and its sharp value, remain open. No explicit finite onset is asserted.

The proof is analytic. The following diagnostic checks run with Python 3 and assertions enabled. The first requires only the standard library. The second uses mpmath.

```sh
python3 -B submission/exact.py
python3 -B submission/integrals.py
```

[Exact rational results](exact.txt) · [Integral comparisons](integrals.txt). These files check intermediate identities, including altered inputs. They do not verify a finite-resolution example.

To typeset the proof using Pandoc and pdfLaTeX, run

```sh
pandoc submission/proof.md --number-sections -s -V geometry:margin=0.8in -V fontsize=11pt -V fontfamily=amsfonts -V colorlinks=true -o proof.pdf
```

Tools included OpenAI Codex (gpt-6.3-astra high), Python, mpmath, Pandoc, pdfLaTeX, Poppler, GitHub tools and web search.

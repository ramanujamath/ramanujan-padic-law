# Draft: revised "Relation to earlier work" for manuscript/main.tex (wave 6, task 1)

Proposal only; main.tex is untouched. It replaces `\subsection{Relation to earlier work}` (main.tex, label
subsec:literature) up to, not including, the paragraph starting `\emph{Level one.}`, and changes two sentences of that
paragraph. Evidence: `notes/literature/prior_results_36.md`, `scripts/prior_results_check.py`,
`data/anomalous/outside/prior_results_check.txt`.

## Why a change is needed

- The current text says "the uniform shape of the law and the formula of Theorem~\ref{thm:c} are new". The shape is not
  new as a statement: Cohen and Guillera (arXiv:2101.12592, 2021, Sections 6.1 and 8) list the congruence
  S_p == P(0)(D/p)p + C_3 L(D,3-p)p^3 mod p^4 for all 36 series, as an observation, and their C_3 equals our c in
  every row. A referee who knows that survey would read the current sentence as overclaiming. The formula for c is
  still new: they find C_3 numerically and give no expression for it.
- Sun's 2011 list conjectures the mod-p^4 law, with our constant, for 16 rows. Citing it is fair to Sun and shows that
  the theorem settles a family of open conjectures, which helps the novelty case.
- Row 11's half sum mod p^4 is Sun (2012), Theorem 1.2, which the current text does not mention.
- Mod p^3: Guo-Zudilin (Row 12, all primes) and Beukers's Thm 1.22 (split primes, levels 2-4) are not mentioned for
  levels 2-4.

## Proposed text (LaTeX)

```latex
\subsection{Relation to earlier work}\label{subsec:literature}
Modulo $p^2$ the congruence of Theorem~\ref{thm:main} without its $p^3$ term holds for all $36$ series by
\cite[Theorem~1]{CDLNS} (see also \cite[Theorem~1.3]{BRSTT}). Zudilin \cite{Zud} conjectured that it holds modulo
$p^3$. At the primes that split in the CM field this follows, for the series of levels $2$, $3$ and $4$ at CM points that
are not elliptic points, from Beukers's modular method \cite[Theorem~1.22]{Beu}; at level one his method gives it up to
sign (Section~\ref{subsec:l1lit} below).

The congruence modulo $p^4$, with the constant $c$ of Table~\ref{tab:series}, was conjectured for all $36$ series by
Cohen and Guillera \cite[Sections~6.1 and~8]{CohGui}, who found the constants numerically; for $16$ of the rows it had
been conjectured earlier by Z.-W.~Sun \cite{SunE,SunOpen}, in terms of $E_{p-3}$, $E_{p-3}(\frac14)$ and
$B_{p-2}(\frac13)$. (In each case the constant agrees with ours: $E_{p-3}\equiv2L(3-p,\chi_{-4})$,
$E_{p-3}(\frac14)\equiv16L(3-p,\chi_{-8})$ and $B_{p-2}(\frac13)\equiv9L(3-p,\chi_{-3})\pmod p$.) Four of these
conjectures were proved by the Wilf--Zeilberger method.
\begin{itemize}
\item Row~1, Bauer's series: Z.-W.~Sun \cite{SunIll} proved $S_p\equiv(\frac{-1}{p})p+p^3E_{p-3}\pmod{p^4}$, refining
Mortenson's congruence modulo $p^3$ \cite{Mort}.
\item Row~2: Mao and Wen \cite[Theorem~1.1]{MaoWen} proved $S_p\equiv(\frac{-1}{p})p-p^3E_{p-3}\pmod{p^4}$, a conjecture
of Sun \cite{SunE}.
\item Row~4: Sun's conjecture $S_p\equiv5(\frac{-1}{p})p-p^3E_{p-3}\pmod{p^4}$ \cite[Conjecture~5.1]{SunE} was proved
by Hu and Mao \cite{HuMao}.
\item Row~11: Mao and Wen \cite[Theorem~1.2]{MaoWen} proved $S_p\equiv3(\frac{-1}{p})p+3p^3E_{p-3}\pmod{p^4}$; modulo
$p^3$ this is due to Zudilin \cite[Theorem~3]{Zud}.
\end{itemize}
Modulo $p^3$ and for all primes, Guo and Zudilin \cite{GuoZud} proved the case of Row~12 with their $q$-microscope.
For Row~20, Zhao \cite{ZhaoMO} conjectured the case $c=-\frac5{1089}$, and a proof is given in \cite{Jha1103};
Z.-H.~Sun \cite{SunZH26} states the congruence modulo $p^3$ for the primes with $(\frac{-58}p)=1$. The half sums
$\sum_{k\le(p-1)/2}$ are known modulo $p^4$ for Rows~1 and~11 \cite{SunIll}, Row~2 \cite{LongPJM}, Row~3 \cite{MaoActa}
and Row~4 \cite{OZ}, and modulo $p^3$ for Row~12 \cite{GuoZud}.

As far as we know, Theorem~\ref{thm:main} is new modulo $p^4$ for the remaining $31$ series, and modulo $p^3$ at the
inert primes for all series except Rows~1, 2, 4, 11 and~12. The formulas for $c$ in Theorems~\ref{thm:c}
and~\ref{thm:l1:intro} appear to be new.
```

In the `\emph{Level one.}` paragraph, two changes:

1. Replace "Modulo $p^3$, Beukers's modular method gives the congruence at ordinary primes for the class-number-one
   arguments $z=1728/j(\tau_0)$ \cite[Theorem~1.27]{Beu}" by "Modulo $p^3$, Beukers's modular method gives the
   congruence up to sign at the primes that split in $\Q(\sqrt D)$ \cite[Theorem~1.26]{Beu}, the sign being left open
   there". (The theorem is 1.27 in arXiv v2 and 1.26 in v3 of 2403.03301; v3 is the version dated after acceptance.
   Please check the number against the published ANT version. The theorem states $\equiv\pm p$ and says "We were unable
   to give an expression for the $\pm$ sign".)
2. Replace "As far as we know, no case of Theorem~\ref{thm:main} at level one was known modulo $p^4$, nor modulo $p^3$
   at supersingular primes." by "No case at level one was known modulo $p^4$, nor modulo $p^3$ at supersingular primes;
   Sun \cite{SunOpen} conjectured the congruence modulo $p^3$ for Rows~31, 34, 35 and~36, Zudilin \cite[(21)]{Zud} for
   Row~34, and Cohen and Guillera \cite{CohGui} the full law with our constants for all eleven rows."

(If the level-one paragraph gets a label, use it for the `\ref{subsec:l1lit}` above; otherwise drop that parenthesis.)

## Bibliography changes

New entries:

```latex
\bibitem{CohGui} H.~Cohen and J.~Guillera, Rational hypergeometric Ramanujan identities for $1/\pi^c$: survey and
generalizations, preprint, arXiv:2101.12592 (2021).
\bibitem{SunOpen} Z.-W.~Sun, Open conjectures on congruences, preprint, arXiv:0911.5665 (version 59, 2011).
\bibitem{GuoZud} V.~J.~W.~Guo and W.~Zudilin, A $q$-microscope for supercongruences, \emph{Adv. Math.} \textbf{346}
(2019), 329--358.
\bibitem{LongPJM} L.~Long, Hypergeometric evaluation identities and supercongruences, \emph{Pacific J. Math.}
\textbf{249} (2011), 405--418.
\bibitem{MaoActa} G.-S.~Mao, Proof of two supercongruences of truncated hypergeometric series ${}_4F_3$, \emph{Acta
Math. Sin. (Engl. Ser.)} \textbf{40} (2024), 1015--1028.
```

(GuoZud DOI 10.1016/j.aim.2019.02.008 and MaoActa DOI 10.1007/s10114-023-1152-8 were checked by earlier scouts /
on the publisher page; LongPJM checked on msp.org: Pacific J. Math. 249(2) (2011) 405-418,
doi:10.2140/pjm.2011.249.405. The journal paper
`manuscript/journal/sec/biblio.tex` already has keys LongPJM, MaoActa; reuse those entries if main.tex shares them.)

To check: the title of `\bibitem{MaoWen}`. main.tex gives "On two supercongruences of truncated hypergeometric series
${}_4F_3$", which is close to the title of Mao's Acta paper. The arXiv version (1910.00779, journal-ref "The Ramanujan
Journal (2021)") is titled "Proof of two supercongruences conjectured by Z.-W. Sun". I could not open the Springer page
(rate-limited), so I did not confirm the journal title.

## Optional: one column for tab:series

A narrow column "known" with entries p^4 (Rows 1, 2, 4, 11), p^3 (Row 12), and blank elsewhere, plus a footnote "all
36 constants as conjectured in \cite{CohGui}". I'd leave the table as it is: the itemized list says the same thing,
and the table is already at full width.

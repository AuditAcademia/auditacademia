# Worked Mathematical Derivations (`reviews/pmid-20016485/r3l1c7-1`)

## 1. Ensembl 52 Protein-Coding Gene Footprint & Sequence-Matched Opportunity Model (`headline`, `1.5`, `6.17`, `8.3`)

For each Ensembl release 52 (`Homo_sapiens.NCBI36.52.gtf.gz`) feature with `source == "protein_coding"` and `feature == "exon"` on chromosomes $c \in \{1, \dots, 22, \text{X}\}$ ($20{,}818$ chromosomal gene spans; $20{,}907$ including `Y`; $21{,}416$ contig–gene pairs across all GTF contigs), define each gene's footprint as the closed 1-based span $[a_g, b_g] = [\min_e a_{g,e},\, \max_e b_{g,e}]$ covering all exons and intervening introns.

At each 1-based coordinate $p$ on chromosome $c$, define the 2-bit strand mask $M_c(p) \in \{0, 1, 2, 3\}$ by setting bit $1$ if $p$ lies in at least one `+`-strand gene footprint and bit $2$ if $p$ lies in at least one `-`-strand gene footprint. For a single-base substitution with `hg18` `+`-strand reference allele $r \in \{A, C, G, T\}$ oriented to its pyrimidine reference ($C$ or $T$):

- $M_c(p) = 0 \implies \text{outside}$
- $M_c(p) = 3 \implies \text{both}$ (overlapping opposite-strand protein-coding gene spans)
- $M_c(p) = 1$ (`+`-strand gene, where `+` is coding/untranscribed and `-` is template/transcribed): transcribed ($T$) iff $r \in \{G, A\}$, untranscribed ($U$) iff $r \in \{C, T\}$
- $M_c(p) = 2$ (`-`-strand gene, where `-` is coding/untranscribed and `+` is template/transcribed): transcribed ($T$) iff $r \in \{C, T\}$, untranscribed ($U$) iff $r \in \{G, A\}$

Evaluating all $23{,}438$ folded `C>T` (`C>T` or `+`-strand `G>A`) rows in `S1` gives:

$$N_T = 2{,}773, \qquad N_U = 4{,}058, \qquad N_{\text{both}} = 50, \qquad N_{\text{outside}} = 16{,}557$$

so the union inside protein-coding gene spans is:

$$N_{\text{genic}}^{\text{C>T}} = N_T + N_U + N_{\text{both}} = 2{,}773 + 4{,}058 + 50 = 6{,}881 \quad \left(\frac{6{,}881}{23{,}438} = 29.3583\%\right)$$

which is $10{,}004 - 6{,}881 = 3{,}123$ below Pleasance et al. (2010, p. 194)'s printed $10{,}004$ ($30\%$), even though $N_T = 2{,}773$ and $N_U = 4{,}058$ match p. 193 and Fig. 2c to the unit. By contrast, across all $33{,}345$ `S1` substitutions:

$$\frac{10{,}004}{33{,}345} = 30.0015\%, \qquad \frac{13{,}164}{33{,}345} = 39.4782\%, \qquad N_{\text{genic}}^{\text{all}} = 4{,}321 + 5{,}634 + 81 = 10{,}036$$

and Table 1's `Coding + UTR + Intronic` rows sum to $292 + 205 + 9{,}543 = 10{,}040$.

To compute expected genic `C>T` counts while holding chromosome and unambiguous oriented trinucleotide $m \in \{A,C,G,T\}\text{C}\{A,C,G,T\}$ fixed across all $23 \times 16 = 368$ strata $(c, m)$, let $S_{c,m}$ be the total number of unambiguous `hg18` sites on chromosome $c$ with oriented cytosine motif $m$ (summing `+`-strand $m$ and `+`-strand $\operatorname{ revcomp }(m)$), $G_{c,m}$ the subset with $M_c(p) \in \{1, 2, 3\}$, $T_{c,m}$ the exclusive transcribed-strand subset, $U_{c,m}$ the exclusive untranscribed-strand subset, and $n_{c,m}$ the observed `C>T` count in stratum $(c, m)$ ($\sum_{c,m} n_{c,m} = 23{,}438$; note $n_{\text{Y}, m} = 0$, so including or omitting `chrY` leaves expectations invariant):

$$E_{\text{genic}} = \sum_{c,m} n_{c,m} \frac{G_{c,m}}{S_{c,m}} = 9{,}516.7384, \qquad E_T = \sum_{c,m} n_{c,m} \frac{T_{c,m}}{S_{c,m}} = 4{,}736.9239, \qquad E_U = \sum_{c,m} n_{c,m} \frac{U_{c,m}}{S_{c,m}} = 4{,}680.6672$$

$$\text{Relative genic deficit} = 1 - \frac{6{,}881}{9{,}516.7384} = 27.6958\%$$

Under an illustrative multiplicative baseline in which the transcribed strand would otherwise experience the untranscribed strand's proportional retention $N_U / E_U$, the additional transcribed-strand shortfall is:

$$\frac{N_U (E_T / E_U) - N_T}{E_{\text{genic}} - N_{\text{genic}}^{\text{C>T}}} = \frac{4{,}058 \times (4{,}736.9239 / 4{,}680.6672) - 2{,}773}{9{,}516.7384 - 6{,}881} = \frac{1{,}333.6946}{2{,}635.7384} = 50.6004\%$$

demonstrating model sensitivity relative to comparing raw strand difference $4{,}058 - 2{,}773 = 1{,}285$ against the mismatched denominator $13{,}164 - 10{,}004 = 3{,}160$.

---

## 2. Exact Rational Binomial Tail Probabilities for `CC>TT` Doublets at `CpG` (`6.3`, `6.7`, `6.8`, `7.13`)

At one decimal place, $\operatorname{round}(100 k / 360, 1) = 10.0 \iff k = 36$ ($35/360 = 9.72\%$, $37/360 = 10.28\%$). Scanning all $33{,}345$ `S1` rows yields $520$ disjoint adjacent base pairs ($1{,}040$ participating rows, zero runs of length $\ge 3$), of which $363$ are `CC>TT` or `GG>AA`. Orienting each pair as `5'-q_0 C C q_3-3'` on `hg18` (`q = seq[p-1 .. p+2]` for `CC>TT`, or $\operatorname{revcomp}(\text{seq}[p-1 .. p+2])$ for `GG>AA`), $297 / 363$ ($81.82\%$) have $q_0 \in \{C, T\}$ and $26 / 363$ ($7.16\%$; $26 / 360 = 7.22\%$) have $q_3 = G$ (`CpG` at the $3'$ cytosine). No $360$-pair subset of $363$ candidates with $26$ `CpG` positives can contain $36$ positives ($23 \le k \le 26$).

For $p_0 = 0.044 = \frac{11}{250}$, exact integer weights $w_j = \binom{n}{j} 11^j \cdot 239^{n-j}$ satisfy $P(K = j) = w_j / 250^n$, so the exact two-sided likelihood-ordering $p$-value and upper tail are:

$$p_{\text{two-sided}}(k; n, 0.044) = \frac{1}{250^n} \sum_{j : w_j \le w_k} w_j, \qquad p_{\text{upper}}(k; n, 0.044) = \frac{1}{250^n} \sum_{j=k}^{n} w_j$$

| $(k, n)$ | Null $p_0$ | Observed $\%$ | Exact two-sided $p$ | One-sided upper $p$ |
| :--- | :---: | :---: | :---: | :---: |
| $(36, 360)$ | $0.044$ | $10.00\%$ | $6.886127 \times 10^{-6}$ | $5.265850 \times 10^{-6}$ |
| $(26, 360)$ | $0.044$ | $7.22\%$ | $0.01390250$ | $0.01005921$ |
| $(26, 363)$ | $0.044$ | $7.16\%$ | $0.01461976$ | $0.01110269$ |
| $(26, 360)$ | $\text{chr2 CpG/C} = \frac{4{,}313{,}444}{95{,}643{,}711} = 0.045099$ | $7.22\%$ | $0.02101598$ | $0.01340028$ |
| $(26, 360)$ | $\text{chr2 CCG/CC} = \frac{1{,}177{,}631}{23{,}911{,}251} = 0.049250$ | $7.22\%$ | $0.05051982$ | $0.03474031$ |
| $(26, 363)$ | $\text{chr2 CCG/CC} = \frac{1{,}177{,}631}{23{,}911{,}251} = 0.049250$ | $7.16\%$ | $0.05234986$ | $0.03781417$ |

On `hg18` `chr2`, unambiguous oriented `C/G` trinucleotides have $52{,}020{,}289 / 95{,}643{,}711 = 54.3897\%$ preceding pyrimidines; a uniform random draw of $N = 100{,}000$ independent sites has $z = (0.53 - p_Y) / \sqrt{p_Y(1 - p_Y)/100{,}000} = -8.8230$ relative to the Methods' printed $53\%$.

---

## 3. Contingency-Table & Coding Ratio Checks (`6.5`, `6.11`, `7.4`, `7.15`, `8.13`)

- **Coding non-synonymous to synonymous count ratio (Table 1 / reconstructed `S4` single-base translations)**:
  $$\frac{N_{\text{missense}} + N_{\text{nonsense}}}{N_{\text{silent}}} = \frac{172 + 15}{105} = \frac{187}{105} = 1.78095$$
  (`S4` prints $168$ Missense, $14$ Nonsense, $104$ Silent, and $13$ `Splice`, of which $6$ `Splice` rows also carry CDS amino-acid coordinates translating to $4$ Missense, $1$ Nonsense, and $1$ Silent, recovering $172 + 15 + 105 = 292$ coding + $7$ splice-only $= 299$).
- **Validation unconfirmed rate across substitution classes (`S1` resolved non-COSMIC calls, $n = 470$)**:
  - `C>T`: $7$ unconfirmed, $344$ somatic ($7 / 351 = 1.9943\%$)
  - Non-`C>T`: $9$ unconfirmed, $110$ somatic ($9 / 119 = 7.5630\%$)
  - Two-sided Fisher's exact test on $\begin{pmatrix} 9 & 110 \\ 7 & 344 \end{pmatrix}$: $p = 0.00717901$.
- **Chromosome `1q` (`chr1:144,101,324..247,165,315`, `S5` $\cap$ `S6`) isolated substitutions ($n_{\text{hom}} = 427$, $n_{\text{het}} = 501$)**:
  - `C>T` share: $352 / 427 = 82.4356\%$ vs $266 / 501 = 53.0938\%$, two-sided Fisher $p = 7.84469 \times 10^{-22}$.
  - `C>A` share: $10 / 427 = 2.3419\%$ vs $95 / 501 = 18.9621\%$, two-sided Fisher $p = 1.82609 \times 10^{-17}$.
  - Preceding pyrimidine within `C>T`: $330 / 352 = 93.7500\%$ vs $242 / 266 = 90.9774\%$, two-sided Fisher $p = 0.216851$.

---

## 4. Exact Non-Cosine 96-Channel Distances for Craig et al. (2016) Fig. 3A (`9.39`, `10.8`)

Let $q \in \mathbb{R}^{96}$ be the height-normalized percentage vector ($\sum_{i=1}^{96} q_i = 100$) extracted from the $96$ vector bar rectangles (`width = 1.6 pt`) on page 6 of `PMC4837349.1.pdf`, and let $p^{(r)} \in \mathbb{R}^{96}$ be the percentage distribution of the $35{,}543$ SNVs in `srep24607-s2.xls` on `hg19` (`35,543 / 35,543` reference matches, vs $7{,}476 / 35{,}543$ on `hg18`) under flanking-base rule $r$. Measuring discrepancy via total variation $\text{TV}(p, q) = \frac{1}{2} \|p - q\|_1$, Euclidean distance $\|p - q\|_2$, and relative $L_2$ error $\|p - q\|_2 / \|q\|_2$ (in percentage points):

| Purine-to-pyrimidine flanking rule $r$ | $5'$-pyr `C>T` ($\%$ of all SNVs) | $\text{TV} = \frac{1}{2}\|p - q\|_1$ (pp) | $\|p - q\|_2$ (pp) | Relative $L_2$ ($\|p - q\|_2 / \|q\|_2$) | Max $|p_i - q_i|$ (pp) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `reverse_complement` (strand-consistent) | $66.7304\%$ ($23{,}718 / 35{,}543$) | $30.2106$ | $18.0017$ | $0.77694$ | $10.7109$ |
| `complement_only` | $57.8117\%$ | $39.0986$ | $19.8339$ | $0.85602$ | $10.4171$ |
| `reverse_only` | $36.0437\%$ | $23.2924$ | $13.9747$ | $0.60314$ | $7.3998$ |
| `unchanged_flanks` (unreversed `+`-strand flanks) | $44.9624\%$ | $1.7956$ | $0.9430$ | $0.04070$ | $0.4760$ |
| Plotted Fig. 3A bars $q$ | $45.3225\%$ (of $72.8490\%$ `C>T`) | $0$ | $0$ | $0$ | $0$ |

Under `unchanged_flanks`, `+`-strand `G[G>A]A` (which is `-`-strand `T[C>T]C`, $\approx 10.44\%$ of all SNVs) is folded into `G[C>T]A` ($10.65\%$ vs plotted $10.36\%$, compared with $0.21\%$ under strand-consistent `reverse_complement`), reducing `T[C>T]C` from $21.29\%$ to $10.84\%$ (plotted $10.58\%$, or $14.52\%$ within `C>T`, matching Craig p. 5's `"T*C (14.5%)"` alongside `"T*A (16.1%)"`).

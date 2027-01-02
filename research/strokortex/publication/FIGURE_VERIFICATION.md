# Figure verification

The six main figures were checked against the author-edited presentation and the archived score tables. The checks below describe numerical agreement and the interpretation of the plotted comparisons.

## Checks

- The main text first references Figures 1 through 6 and their panels in sequence. Supplementary references use S1–S9.
- The 18 native charts in Figures 3–6 contain 134 cached numerical values that matched the figure data table to 1e-5. The 8 displayed cells of Figure 3E and 14 non-missing cells of Figure 5A agreed with their source tables at displayed precision. Two Figure 5A cells remain missing.
- Figure 3C whiskers show the minimum and maximum of 16 paired draws. These summarize the draws and do not estimate across-donor uncertainty.
- Figure 4A compares measured RNA, zero query, permuted labels and shared templates. Figure 4D shows query support. Figure 4E compares the same templates within each of nine pools. The two CHOOSE batches originate from the same H9 cell line.
- Figure 5A reports a weighted overall reduction of 4.84% against the same-target predictor. Figure 5B presents zero-change absolute MSE. D2 is day 12 and the remaining donors are day 14.
- Figure 6D was checked against the source data at displayed precision.
- Figure 2D retains the bottom axis and light grid. The black zero reference line is absent in the author-edited figure.

## Caption checks

1. Define the availability-preserving label permutation in Figure 4A. The same-target line ranks templates using measured RNA, while the zero-RNA query ranks the same templates by magnitude.
2. Figures 3B, 4B and 4C use truncated vertical ranges. Retain the visible tick labels at publication size and specify the displayed ranges in the captions.
3. Figure 4E excludes pool 137120 because it has no eligible queries. Figure 3C includes the pool.
4. Keep the biological units clear: Figure 5 uses four cortical donors, Figures 3–4 use two batches from one H9 line, and Figure 6 uses four microglial and 12 monocyte donors.

This audit checks the displayed values against the supplied score tables. The separate [computational replay](reproducibility/) documents which stages were reconstructed from processed expression and which used cached products.

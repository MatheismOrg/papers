A19, 1 December 2026: the paper's three figures and the pooled comparison of Section 6.3.

pooled81.py         One pooled error over the 310 systems of the benchmark, each weighing equally (a CLASH cluster's
                    center and 100 to 600 kpc errors are averaged), for the final formula (held out), MOND's relation
                    and standard halos, with a paired bootstrap of systems. Definitions are those of compare62_boot.py.
                    A summary computed after the results were known, under no protocol. Run from one_formula/ in a run
                    tree (see ../README.md, "Run it"): PYTHONPATH=. python3 t81_figures_pooled/pooled81.py
res81_pooled.json   Its output: 0.2214 dex (formula), 0.3626 (MOND), 0.2540 (standard halos, with the clusters' hot gas
                    counted as in Table 8). The first version of 1 December left that gas out (0.2546); an outside
                    audit found it the same day.
make_figs.py        Draws the figures. Figures 1 and 2 use the numbers of Tables 7 to 9 of the paper, typed in the
                    script; Figure 3 reads res61_MOGF0IESBC_primary.json. The script names the folder of the session
                    in which it ran; change the path S at its top to your run tree.
fig1.pdf fig2.pdf fig3.pdf   Files as drawn. In the paper, fig2.pdf is Figure 1 (the steps), fig1.pdf is Figure 2
                    (against MOND and standard halos) and fig3.pdf is Figure 3 (each system).

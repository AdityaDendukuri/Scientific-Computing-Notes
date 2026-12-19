# cs111-notes
Collection of notes and demo code for UCSB CS111 - Introduction to Computational Science


## How to run
The notes are the markdown files in `book/`, one per chapter. `book/index.md` sets the chapter order.

Whenever you edit a chapter, run `make all`, and it will generate the web pages (`book/_site`) and the PDF (`main.pdf`) in the Cornell style. `make siam` and `make siam-pdf` build the same text in the SIAM style.

The Julia code shown in the book is in `code/`. `julia code/test.jl` tests it and checks that every listing in the book matches it. `julia code/figures.jl` redraws the figures (needs gnuplot).

Requires Quarto, and LaTeX for the PDFs.

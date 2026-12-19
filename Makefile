.PHONY: all html pdf siam siam-pdf clean
.DEFAULT_GOAL := all

all: html pdf

html:
	quarto render book

pdf:
	quarto render book --profile cornell-pdf --to pdf
	cp book/_pdf/scientific-computing.pdf main.pdf

siam:
	quarto render book --profile siam

siam-pdf:
	quarto render book --profile siam-pdf --to pdf

clean:
	rm -rf book/_site book/_site-siam book/_pdf book/_pdf-siam book/.quarto

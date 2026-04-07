.PHONY: all build watch clean help

# Default target
all: build

# Build the PDF
build:
	typst compile main.typ

# Watch for changes and rebuild automatically
watch:
	typst watch main.typ

# Clean generated files
clean:
	rm -f main.pdf

# Show help
help:
	@echo "Available targets:"
	@echo "  make build  - Compile the thesis to PDF"
	@echo "  make watch  - Watch for changes and rebuild automatically"
	@echo "  make clean  - Remove generated PDF files"
	@echo "  make help   - Show this help message"

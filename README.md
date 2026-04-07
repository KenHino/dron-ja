[![typst-macos-manual](https://github.com/KenHino/dron/actions/workflows/build.yaml/badge.svg)](https://github.com/KenHino/dron/actions/workflows/build.yaml)

# dron
PhD thesis

## About

This repository contains the source files for a PhD thesis written in [Typst](https://typst.app/), a modern markup-based typesetting system.

## Prerequisites

To compile this thesis, you need to have Typst installed. You can install it in several ways:

### Using Homebrew (macOS/Linux)
```bash
brew install typst
```
```bash
brew install --cask font-udev-gothic
```

### Using Cargo (Rust package manager)
```bash
cargo install --git https://github.com/typst/typst --locked typst-cli
```

### Download prebuilt binaries
Download from the [Typst releases page](https://github.com/typst/typst/releases)

## Project Structure

- `main.typ` - Main thesis document
- `template.typ` - Thesis template with formatting and layout
- `references.bib` - Bibliography file for citations
- `Makefile` - Build automation

## Building the Thesis

### Compile once
```bash
make build
```
or
```bash
typst compile main.typ
```

### Watch mode (auto-rebuild on changes)
```bash
make watch
```
or
```bash
typst watch main.typ
```

### Clean generated files
```bash
make clean
```

## Editing

Edit `main.typ` to add your thesis content. The template supports:
- Automatic title page generation
- Table of contents
- Chapter numbering
- Bibliography support

For more information on Typst syntax, see the [Typst documentation](https://typst.app/docs).


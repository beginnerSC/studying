# PDF to Markdown Converter Setup

This guide will help you convert PDFs with math equations to Markdown format using Marker.

## Installation

1. **Install dependencies** (this will install Marker):
   ```bash
   poetry install
   ```

2. **First run will download models** (~1-2GB):
   - Models are automatically downloaded on first use
   - This happens once and is cached for future use

## Usage

### Option 1: Command Line (Marker directly)

**Basic conversion:**
```bash
poetry run marker_single path/to/your_paper.pdf
```

**Force OCR for better math equation handling:**
```bash
poetry run marker_single path/to/your_paper.pdf --force_ocr
```

**Specify output directory:**
```bash
poetry run marker_single path/to/your_paper.pdf --output_dir ./output
```

### Option 2: Using the Python Script

The included `convert_pdf.py` script provides a simple interface:

```bash
# Basic usage (saves to same directory as PDF)
poetry run python convert_pdf.py path/to/your_paper.pdf

# Specify custom output directory
poetry run python convert_pdf.py path/to/your_paper.pdf ./output
```

## Features

✅ **Math Equations**: LaTeX equations are preserved in Markdown format (fenced with `$$`)  
✅ **Tables**: Formatted tables  
✅ **Images**: Extracted and saved  
✅ **Code Blocks**: Fenced with triple backticks  
✅ **Local Processing**: Everything runs on your machine (no API keys needed)

## Example

After conversion, your PDF will be converted to Markdown that looks like:

```markdown
# Introduction

This paper presents a novel approach to solving the equation:

$$E = mc^2$$

Where $E$ represents energy and $m$ represents mass...
```

## Tips

- Use `--force_ocr` flag if you see garbled text in math equations
- For the best quality: `marker_single file.pdf --force_ocr --use_llm` (requires Google API key)
- The first run will be slower due to model downloads

## Next Steps

Once you have the Markdown files, you can:
1. Share them directly with me for analysis
2. Use them in your Jupyter Book project
3. Edit them as needed

## Need Help?

- [Marker Documentation](https://github.com/VikParuchuri/marker)
- Check for errors in the console output

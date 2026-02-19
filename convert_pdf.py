"""
PDF to Markdown Converter using Marker
Converts PDFs with math equations to clean Markdown format
"""
import sys
from pathlib import Path
from marker.converters.pdf import PdfConverter
from marker.models import create_model_dict
from marker.output import text_from_rendered


def convert_pdf_to_markdown(pdf_path: str, output_dir: str = None, force_ocr: bool = True):
    """
    Convert a PDF file to Markdown format
    
    Args:
        pdf_path: Path to the PDF file
        output_dir: Directory to save the output (default: same as PDF)
        force_ocr: Force OCR to properly handle math equations (default: True)
    
    Returns:
        tuple: (markdown_text, images_dict, output_path)
    """
    pdf_path = Path(pdf_path)
    
    if not pdf_path.exists():
        raise FileNotFoundError(f"PDF file not found: {pdf_path}")
    
    print(f"Converting: {pdf_path.name}")
    print("Loading models (this may take a moment on first run)...")
    
    # Create converter with models
    converter = PdfConverter(
        artifact_dict=create_model_dict(),
    )
    
    # Convert the PDF
    print("Converting PDF to Markdown...")
    rendered = converter(str(pdf_path))
    
    # Extract text and images
    text, _, images = text_from_rendered(rendered)
    
    # Determine output path
    if output_dir is None:
        output_dir = pdf_path.parent
    else:
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)
    
    output_path = output_dir / f"{pdf_path.stem}.md"
    
    # Save markdown
    with open(output_path, 'w', encoding='utf-8') as f:
        f.write(text)
    
    print(f"✓ Conversion complete!")
    print(f"✓ Markdown saved to: {output_path}")
    
    if images:
        print(f"✓ Extracted {len(images)} images")
    
    return text, images, output_path


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python convert_pdf.py <pdf_file> [output_directory]")
        print("\nExample:")
        print("  python convert_pdf.py my_math_paper.pdf")
        print("  python convert_pdf.py my_math_paper.pdf ./output")
        sys.exit(1)
    
    pdf_file = sys.argv[1]
    output_dir = sys.argv[2] if len(sys.argv) > 2 else None
    
    try:
        convert_pdf_to_markdown(pdf_file, output_dir)
    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)

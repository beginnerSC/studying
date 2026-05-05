# Studying

This project is for me to study academic papers in financial engineering, mostly on time series and numerical methods for now. The papers are in docs/references. I want to take notes later on, with the help from an AI agent.

I have some papers converted from pdf to md files manually using marker so that AI agent can read it. 

I tried to run marker on GPU but my computer crashed twice. Maybe the hardware is not enough. Running the CPU version for now but it is very slow: 14 page paper took an hour to convert. And, since the conversion is very slow, local mcp server calling marker is not feasible. I'm keeping the below notes on GPU-Enabled Environment Setup for future reference (when I have a better computer). 

How to convert a pdf to md: 

```cmd
marker_single docs/reference/queue/sparse_grid_spectrol_method.pdf --output_dir docs/md
```

Or, convert all pdfs in a folder to mds

```cmd
marker docs/reference/queue --output_dir docs/md
```

Also check out `PDF_CONVERTER_README.md` put together by AI. 


## GPU-Enabled Environment Setup 

This project uses `marker-pdf` with GPU acceleration for fast PDF-to-Markdown conversion. Follow these steps to set up the environment from scratch:

### Prerequisites
- Python 3.12+
- Poetry package manager
- NVIDIA GPU with CUDA drivers (GTX 1080 or compatible)
- NVIDIA CUDA Toolkit 12.1+ installed

### Setup Steps

#### 1. Create Poetry Environment
```powershell
poetry install
```

#### 2. Remove CPU-Only PyTorch
Poetry installs CPU-only PyTorch by default. Replace it with CUDA-enabled version:

```powershell
poetry run pip uninstall torch torchvision -y
```

#### 3. Install PyTorch with CUDA 12.1 Support

```powershell
poetry run pip install torch torchvision --index-url https://download.pytorch.org/whl/cu121
```

#### 4. Verify GPU Setup
```powershell
poetry run python -c "import torch; print('Torch:', torch.__version__); print('CUDA available:', torch.cuda.is_available()); print('GPU:', torch.cuda.get_device_name(0) if torch.cuda.is_available() else 'None')"
```

Expected output:
```
Torch: 2.5.1+cu121
CUDA available: True
GPU: NVIDIA GeForce GTX 1080
```

#### 5. Verify marker-pdf Works
```powershell
poetry run python -c "from marker.converters.pdf import PdfConverter; print('✓ Marker imported'); import torch; print(f'✓ Torch {torch.__version__} with CUDA')"
```

### If Environment Breaks

If the venv becomes corrupted (common with PyTorch compatibility issues):

```powershell
# Remove broken venv
Remove-Item -Recurse -Force "$env:APPDATA\Local\pypoetry\Cache\virtualenvs\studying*"

# Regenerate lock file and reinstall
poetry lock --no-interaction
poetry install

# Install CUDA PyTorch
poetry run pip install torch torchvision --index-url https://download.pytorch.org/whl/cu121
```

### GPU Performance Note
The first PDF conversion may be slow (model downloading), but subsequent conversions with GPU acceleration are significantly faster than CPU-only processing.

### Troubleshooting
- **CUDA not available**: Check that NVIDIA drivers are installed (`nvidia-smi`)
- **Import errors**: Usually due to torch version conflicts; reinstall torch with CUDA support
- **Slow conversion**: Verify GPU is being used with `nvidia-smi` in another terminal during conversion 
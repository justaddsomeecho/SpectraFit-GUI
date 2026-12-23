# SpectraFit GUI

Fit individual spectra or batch-process a CSV using a shared peak model.
The app uses peak functions from the original [SpectraFit repository](https://github.com/Anselmoo/spectrafit).

## Windows x64

Download the ZIP from [Beta 0.9](https://github.com/justaddsomeecho/SpectraFit-GUI/releases/tag/v0.9-beta), extract the whole folder and run **SpectraFit GUI.exe**. See [the user guide](README.txt) for input formats and fitting instructions.

## Run from source

With Python 3.13 x64 and Tk installed, run the following in PowerShell.

```powershell
python -m pip install -r requirements.txt
python app.py
```

## Build on Windows

Use a dedicated base Python installation with the dependencies installed there.
The bundler copies files from Python's base directory. Run `./build.ps1`
with the .NET Framework 4.x C# compiler installed. Distribute the entire
`dist/SpectraFit GUI` folder.

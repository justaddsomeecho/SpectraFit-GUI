$ErrorActionPreference = 'Stop'
Set-Location $PSScriptRoot
python bundle.py
if ($LASTEXITCODE) {throw 'Runtime copy failed'}
python make_icon.py
if ($LASTEXITCODE) {throw 'Icon generation failed'}
Copy-Item app.py,SpectraFit.ico 'dist/SpectraFit GUI/'
& "$env:WINDIR\Microsoft.NET\Framework64\v4.0.30319\csc.exe" /nologo /target:winexe /platform:x64 /win32icon:SpectraFit.ico '/out:dist/SpectraFit GUI/SpectraFit GUI.exe' /reference:System.Windows.Forms.dll Launcher.cs
if ($LASTEXITCODE) {throw 'Launcher build failed'}
Copy-Item README.txt 'dist/SpectraFit GUI/'

@echo off
REM Double-click to start GATE Control Lab
cd /d "%~dp0"
python -c "import numpy, matplotlib" 2>nul || (
  echo Installing numpy and matplotlib ...
  python -m pip install --user numpy matplotlib
)
python "%~dp0gate_control_lab.py"
if errorlevel 1 pause

@echo off
REM Kolam-Knot Antenna Studio launcher (double-click)
cd /d "%~dp0"
py -3.13 kolam_app.py
if errorlevel 1 (
  echo.
  echo If PySide6 is missing, run:  py -3.13 -m pip install PySide6
  pause
)

@echo off
setlocal
if exist "%USERPROFILE%\miniconda3\pythonw.exe" (
    start "BlackHoleSim" "%USERPROFILE%\miniconda3\pythonw.exe" "%~dp0tools\observatoire\app.py"
    exit /b
)
where pythonw.exe >nul 2>nul
if errorlevel 1 (
    echo Python avec Tk est requis. Voir docs\OBSERVATOIRE.md.
    pause
    exit /b 1
)
start "BlackHoleSim" pythonw.exe "%~dp0tools\observatoire\app.py"

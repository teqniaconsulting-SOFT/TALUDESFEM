@echo off
REM ============================================================
REM  TaludesFEM - construir el ejecutable unico (Windows)
REM  Requisito: Python 3.11 o superior instalado (python.org),
REM  marcando "Add python.exe to PATH".
REM  Resultado: dist\TaludesFEM.exe  (un solo archivo, ~120-160 MB)
REM ============================================================
cd /d %~dp0
python -m venv .venv
call .venv\Scripts\activate.bat
python -m pip install --upgrade pip
pip install -r requirements.txt
pyinstaller --noconfirm TaludesFEM.spec
echo.
echo Listo: dist\TaludesFEM.exe
pause

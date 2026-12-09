# -*- mode: python ; coding: utf-8 -*-
# Construir:  pyinstaller TaludesFEM.spec   ->  dist/TaludesFEM(.exe) en un solo archivo
from PyInstaller.utils.hooks import collect_data_files, collect_submodules

hidden = ["scipy.optimize", "scipy.sparse.linalg", "scipy.special", "PIL.Image"]
hidden += collect_submodules("docx") + collect_submodules("openpyxl") + collect_submodules("reportlab")
datos = collect_data_files("docx") + collect_data_files("reportlab")
excluir = ["PySide6.QtWebEngineCore", "PySide6.QtWebEngineWidgets", "PySide6.Qt3DCore",
           "PySide6.QtQuick", "PySide6.QtQml", "PySide6.QtMultimedia", "PySide6.QtPdf",
           "PySide6.QtCharts", "PySide6.QtDataVisualization", "PySide6.QtNetwork",
           "tkinter", "IPython", "pytest", "pandas", "sympy"]

a = Analysis(["app_talud.py"], pathex=["."], hiddenimports=hidden, excludes=excluir,
             datas=datos, binaries=[])
pyz = PYZ(a.pure)
exe = EXE(pyz, a.scripts, a.binaries, a.datas, [],
          name="TaludesFEM", debug=False, strip=False, upx=False,
          console=False, onefile=True)

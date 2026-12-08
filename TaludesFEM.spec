# -*- mode: python ; coding: utf-8 -*-
# Construir:  pyinstaller TaludesFEM.spec   ->  dist/TaludesFEM(.exe) en un solo archivo
hidden = ["scipy.optimize", "scipy.sparse.linalg", "scipy.special"]
excluir = ["PySide6.QtWebEngineCore", "PySide6.QtWebEngineWidgets", "PySide6.Qt3DCore",
           "PySide6.QtQuick", "PySide6.QtQml", "PySide6.QtMultimedia", "PySide6.QtPdf",
           "PySide6.QtCharts", "PySide6.QtDataVisualization", "PySide6.QtNetwork",
           "tkinter", "IPython", "pytest", "pandas", "sympy"]

a = Analysis(["app_talud.py"], pathex=["."], hiddenimports=hidden, excludes=excluir,
             datas=[], binaries=[])
pyz = PYZ(a.pure)
exe = EXE(pyz, a.scripts, a.binaries, a.datas, [],
          name="TaludesFEM", debug=False, strip=False, upx=False,
          console=False, onefile=True)

# -*- mode: python ; coding: utf-8 -*-
# Build command (inside Programa/ with a clean venv):
#   pyinstaller --clean main.spec

a = Analysis(
    ['main.py'],
    pathex=[],
    binaries=[],
    datas=[
        ('templates', 'templates'),
        ('static', 'static'),
        ('Instrumental_data.csv', '.'),
        ('Experimental_data.csv', '.'),
    ],
    hiddenimports=['waitress'],
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=[
        'matplotlib', 'pandas', 'plotly', 'PySide6', 'shiboken6', 'PyQt5', 'PyQt6',
        'tkinter', 'pytest', 'selenium', 'PIL', 'yt_dlp', 'Cryptodome', 'pygments',
        'requests', 'trio', 'websockets', 'mutagen', 'fontTools', 'IPython',
        'notebook', 'contourpy', 'cycler', 'kiwisolver',
    ],
    noarchive=False,
    optimize=1,
)
pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    a.binaries,
    a.datas,
    [],
    name='SizeStrainModel',
    icon='static/ssm.ico',
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=True,
    upx_exclude=[],
    runtime_tmpdir=None,
    console=True,
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
)

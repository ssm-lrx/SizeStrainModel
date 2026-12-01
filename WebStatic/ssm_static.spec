# -*- mode: python ; coding: utf-8 -*-
# Ultra-lightweight standalone Windows build from WebStatic/ (Python stdlib only)
# Build command:
#   pyinstaller --clean -y --distpath ..\Programa\dist ssm_static.spec

a = Analysis(
    ['launcher.py'],
    pathex=[],
    binaries=[],
    datas=[
        ('index.html', 'web'),
        ('app.js', 'web'),
        ('ssm_engine.js', 'web'),
        ('static', 'web/static'),
        ('data', 'web/data'),
    ],
    hiddenimports=[],
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=[
        'numpy', 'scipy', 'flask', 'werkzeug', 'jinja2', 'waitress',
        'matplotlib', 'pandas', 'plotly', 'PySide6', 'shiboken6', 'PyQt5', 'PyQt6',
        'tkinter', 'pytest', 'selenium', 'PIL', 'yt_dlp', 'Cryptodome', 'pygments',
        'requests', 'trio', 'websockets', 'mutagen', 'fontTools', 'IPython',
        'notebook', 'unittest', 'pydoc', 'doctest', 'xmlrpc', 'sqlite3', 'ssl',
    ],
    noarchive=False,
    optimize=2,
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

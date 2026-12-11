@echo off
chcp 65001 >nul
title MetaSim CO2
cd /d "%~dp0"

if not exist "app.py" (
  echo [ERROR] Descomprima TODO el ZIP y ejecute este archivo desde la carpeta extraida.
  pause & exit /b
)

rem --- Buscar un Python REAL (el acceso directo de Microsoft Store no sirve) ---
set PY=
py -3 -c "import sys" >nul 2>&1 && set PY=py -3
if not defined PY ( python -c "import sys" >nul 2>&1 && set PY=python )

if not defined PY (
  echo Python no esta instalado en este equipo.
  echo Se intentara instalar automaticamente con winget...
  echo.
  winget install -e --id Python.Python.3.12 --scope user --accept-package-agreements --accept-source-agreements
  echo.
  echo ============================================================
  echo  Si la instalacion termino bien: CIERRE esta ventana y vuelva
  echo  a ejecutar iniciar_windows.bat.
  echo  Si fallo: descargue Python desde https://www.python.org/downloads/
  echo  e instalelo marcando "Add python.exe to PATH".
  echo ============================================================
  pause & exit /b
)

echo Usando: %PY%
%PY% --version
echo.
echo Instalando/verificando dependencias (solo tarda la primera vez)...
%PY% -m pip install --user -r requirements.txt
if errorlevel 1 (
  echo.
  echo [ERROR] Fallo la instalacion de dependencias. Copie el mensaje de arriba y envielo.
  pause & exit /b
)

echo.
echo Iniciando servidor... el navegador se abrira solo.
echo NO CIERRE ESTA VENTANA mientras use el programa.
%PY% app.py
echo.
echo El servidor se detuvo. Si aparecio un error arriba, envie una captura.
pause

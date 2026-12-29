@echo off
rem ################################################################################################
rem                                    Install BasisREMY.bat
rem ################################################################################################
rem
rem  Authors: J. P. Merkofer (j.p.merkofer@tue.nl)
rem
rem  Created: 2026-12-23
rem
rem  Purpose: BasisREMY on Windows by a double-click: an environment of its own under
rem           %USERPROFILE%\.basisremy (%SystemDrive%\BasisREMY\<user>, where the user name has a
rem           space) with Python and R (environment.yml), Octave's own Windows build beside it,
rem           BasisREMY from this folder, the engines' code, and the GUI as a Start-menu and
rem           desktop shortcut. Nothing else on the PC is touched, and no administrator is asked.
rem           Docker is not needed; BasisREMY uses it only where these runtimes fail. Run again,
rem           it installs anew.
rem
rem ################################################################################################
setlocal
cd /d "%~dp0"
if not defined BASISREMY_HOME set "BASISREMY_HOME=%USERPROFILE%\.basisremy"
rem a user name with a space: a folder without one, as MSYS2 and Rtools take theirs, since
rem pip's programs, and Octave as oct2py starts it, take no path with a space
if not "%BASISREMY_HOME%"=="%BASISREMY_HOME: =%" set "BASISREMY_HOME=%SystemDrive%\BasisREMY\%USERNAME: =%"
set "MAMBA=%BASISREMY_HOME%\bin\micromamba.exe"
set "ENVIRONMENT=%BASISREMY_HOME%\env"
rem the Octave and Octave packages of basisremy/docker/dockerfile, and the spant of
rem basisremy/core/spant_manager.py
set "OCTAVE=octave-11.3.0-w64"
set "OCTAVE_SHA256=b0e1bc72a87abe4e2a0cf7e76b7727d8fde5c99ec049c1576f095280c3e48e5a"
set "CONTROL=4.3.0"
set "SIGNAL=1.4.9"
for /f "tokens=2 delims='" %%v in ('findstr /b /c:"SPANT_VERSION = " basisremy\core\spant_manager.py') do set "SPANT=%%v"
set "RUN="%MAMBA%" run --root-prefix "%BASISREMY_HOME%\micromamba" --prefix "%ENVIRONMENT%""
if not exist "%BASISREMY_HOME%\bin" mkdir "%BASISREMY_HOME%\bin"

echo 1/7  micromamba, which fetches the environment
curl.exe -fL --progress-bar -o "%MAMBA%" ^
    https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-win-64.exe
if %errorlevel% neq 0 goto :stopped

echo 2/7  Python and R, into %ENVIRONMENT%
"%MAMBA%" create --yes --root-prefix "%BASISREMY_HOME%\micromamba" --prefix "%ENVIRONMENT%" ^
    --file environment.yml
if %errorlevel% neq 0 goto :stopped

echo 3/7  Octave 11.3, which conda does not have for Windows, with control %CONTROL% and signal %SIGNAL%
rem from GNU, or where GNU's server does not answer from its mirrors; either way GNU's own zip
curl.exe -fL --retry 3 --progress-bar -o "%BASISREMY_HOME%\%OCTAVE%.zip" ^
    https://ftp.gnu.org/gnu/octave/windows/%OCTAVE%.zip
if %errorlevel% neq 0 curl.exe -fL --retry 3 --progress-bar -o "%BASISREMY_HOME%\%OCTAVE%.zip" ^
    https://ftpmirror.gnu.org/octave/windows/%OCTAVE%.zip
if %errorlevel% neq 0 goto :stopped
certutil -hashfile "%BASISREMY_HOME%\%OCTAVE%.zip" SHA256 | findstr /i /x "%OCTAVE_SHA256%" > nul
if %errorlevel% neq 0 echo The download is not GNU's Octave zip. & goto :stopped
if exist "%BASISREMY_HOME%\%OCTAVE%" rmdir /s /q "%BASISREMY_HOME%\%OCTAVE%"
tar.exe -xf "%BASISREMY_HOME%\%OCTAVE%.zip" -C "%BASISREMY_HOME%"
if %errorlevel% neq 0 goto :stopped
del "%BASISREMY_HOME%\%OCTAVE%.zip"
rem on the environment's PATH whenever it is active, after its own programs
mkdir "%ENVIRONMENT%\etc\conda\activate.d" 2> nul
> "%ENVIRONMENT%\etc\conda\activate.d\octave.bat" ^
    echo @set "PATH=%%PATH%%;%BASISREMY_HOME%\%OCTAVE%\mingw64\bin"
rem MSYS2's first start, which the package builds below use: what Octave's own post-install.bat
rem does first; not that file, whose last line (octave.bat in parentheses) breaks off this
rem installer where the PATH holds a parenthesis, as C:\Program Files (x86)\... does
"%BASISREMY_HOME%\%OCTAVE%\usr\bin\bash.exe" --login -c echo < nul
if %errorlevel% neq 0 goto :stopped
rem it brings control 4.2.1 and signal 1.4.7: the Docker image's, built with its own compilers,
rem first on the PATH, so that no other MinGW (Rtools, a runner's C:\mingw64) links them
setlocal
set "PATH=%BASISREMY_HOME%\%OCTAVE%\mingw64\bin;%BASISREMY_HOME%\%OCTAVE%\usr\bin;%PATH%"
"%BASISREMY_HOME%\%OCTAVE%\mingw64\bin\octave-cli.exe" --no-gui --quiet --eval "pkg install -global https://github.com/gnu-octave/pkg-control/releases/download/control-%CONTROL%/control-%CONTROL%.tar.gz; pkg install -global https://github.com/gnu-octave/octave-signal/releases/download/%SIGNAL%/signal-%SIGNAL%.tar.gz; pkg load signal control; assert(strcmp(pkg('list', 'control'){1}.version, '%CONTROL%')); assert(strcmp(pkg('list', 'signal'){1}.version, '%SIGNAL%')); disp(version())"
if %errorlevel% neq 0 endlocal & goto :stopped
endlocal

echo 4/7  spant %SPANT%, built by R
rem R warns where a build fails; the check stops
%RUN% Rscript -e "remotes::install_version('spant', version = '%SPANT%', upgrade = 'never', repos = 'https://cloud.r-project.org'); stopifnot(packageVersion('spant') == '%SPANT%')"
if %errorlevel% neq 0 goto :stopped

echo 5/7  BasisREMY
%RUN% pip install .
if %errorlevel% neq 0 goto :stopped

echo 6/7  the engines' code, at the versions BasisREMY pins
%RUN% basisremy --fetch-engines
if %errorlevel% neq 0 echo Not all of it could be fetched (see above): BasisREMY fetches the rest when it is first used.

echo 7/7  the app
%RUN% basisremy --install-shortcut
if %errorlevel% neq 0 goto :stopped
%RUN% basisremy --check

echo.
echo BasisREMY is installed: open it from the Start menu or the desktop.
pause
exit /b 0

:stopped
echo.
echo The installation stopped; the lines above say where. Open this file again to retry.
pause
exit /b 1

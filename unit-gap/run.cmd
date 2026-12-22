@echo off
setlocal
cd /d "%~dp0"
call "%USERPROFILE%\PrimeLabCUDA2\prime.cmd" primes 1 262144 > list.csv 2>receipt.json
if errorlevel 1 exit /b 1
more +1 list.csv > primes.txt
call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat" > nul
nvcc -O3 -std=c++17 -arch=sm_86 frontier.cu -o frontier.exe > compile.log 2>&1
if errorlevel 1 exit /b 2
frontier.exe 84 primes.txt > check84.log 2>&1
if errorlevel 1 exit /b 3
frontier.exe 88 primes.txt > check88.log 2>&1
if errorlevel 1 exit /b 4

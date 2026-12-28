# Runs inside Windows Sandbox at logon (scripts/sandbox_test.py): the clean-install gate of Phase 5.5.
param([string]$Setup, [string]$Pack, [string]$Lmp)
$ErrorActionPreference = "Continue"
$in = "$env:USERPROFILE\Desktop\in"
$out = "$env:USERPROFILE\Desktop\out"
function Note($text) { Add-Content -Path "$out\summary.txt" -Value $text }
$t0 = Get-Date
Note "clean-install gate, $(Get-Date -Format s)"

# 1. the installer, silently and per user
$p = Start-Process -FilePath "$in\$Setup" -ArgumentList "/VERYSILENT", "/SUPPRESSMSGBOXES", "/NORESTART", "/CURRENTUSER", "/LOG=$out\install.log" -Wait -PassThru
$app = "$env:LOCALAPPDATA\Programs\MolForge"
Note "install: exit $($p.ExitCode); MolForge.exe present: $(Test-Path "$app\MolForge.exe")"
# the PATH entry (task addtopath): in the user's registry, and found by a shell started with the new PATH
$userPath = (Get-ItemProperty -Path HKCU:\Environment -Name Path -ErrorAction SilentlyContinue).Path
$env:PATH = [Environment]::GetEnvironmentVariable("Path", "Machine") + ";" + $userPath
$found = (Get-Command molforge-cli -ErrorAction SilentlyContinue).Source
Note "PATH: user Path has the app folder: $($userPath -split ';' -contains $app); molforge-cli found at: $found"

# 2. the window opens; what is installed
$p = Start-Process -FilePath "$app\MolForge.exe" -ArgumentList "--selftest", "$out\selftest.txt" -Wait -PassThru
Note "selftest: exit $($p.ExitCode)"
& "$app\molforge-cli.exe" tools status *> "$out\tools_before.txt"

# 3. the programs MolForge gets itself: the AmberTools pack from file, Open Babel and xtb from pinned sources
& "$app\molforge-cli.exe" tools install-pack "$in\$Pack" *> "$out\install_pack.txt"
Note "pack: exit $LASTEXITCODE"
& "$app\molforge-cli.exe" tools install openbabel xtb *> "$out\install_tools.txt"
Note "openbabel + xtb: exit $LASTEXITCODE"
$env:MOLFORGE_LAMMPS = $Lmp
& "$app\molforge-cli.exe" tools status *> "$out\tools_after.txt"

# 4. the Chapter 1 density path: ethanol, Gasteiger (no ORCA here), a short NVT and NPT on the CPU
$proj = "$env:USERPROFILE\Documents\first_project"
& "$app\molforge-cli.exe" slice $proj --smiles CCO --name ethanol --count 100 --density 0.7 --charges gasteiger --nvt-ps 2 --npt-ps 5 --accel cpu --threads 2 *> "$out\slice.txt"
Note "density path: exit $LASTEXITCODE"
Copy-Item -Recurse -Force $proj "$out\first_project" -ErrorAction SilentlyContinue

# 4b. a problem report from the installed build (Phase 5.6): written, with the log the runs above left
& "$app\molforge-cli.exe" report "$out\report.zip" --note "sandbox gate" *> "$out\report.txt"
$entries = ""
if (Test-Path "$out\report.zip") {
    Add-Type -AssemblyName System.IO.Compression.FileSystem
    $z = [System.IO.Compression.ZipFile]::OpenRead("$out\report.zip")
    $entries = ($z.Entries | ForEach-Object { $_.FullName }) -join ", "
    $z.Dispose()
}
Note "report: exit $LASTEXITCODE; has the log: $($entries -like '*logs/molforge.log*'); files: $entries"

# 5. uninstall: the PATH entry goes with it
$p = Start-Process -FilePath "$app\unins000.exe" -ArgumentList "/VERYSILENT", "/SUPPRESSMSGBOXES", "/NORESTART" -Wait -PassThru
Start-Sleep -Seconds 5                      # the uninstaller hands over to a copy of itself and returns at once
$userPath = (Get-ItemProperty -Path HKCU:\Environment -Name Path -ErrorAction SilentlyContinue).Path
Note "uninstall: exit $($p.ExitCode); app folder still on PATH: $($userPath -split ';' -contains $app); MolForge.exe left: $(Test-Path "$app\MolForge.exe")"
Note "elapsed: $([int]((Get-Date) - $t0).TotalSeconds) s"
Set-Content -Path "$out\done.txt" -Value "done"
Stop-Computer -Force

; Inno Setup script for the MolForge Windows installer (Phase 5.5). Built by scripts/build_installer.py, which
; passes the version and the folders: ISCC /DAppVersion=0.5.0 /DSourceDir=... /DOutputDir=... packaging\molforge.iss
; Per-user install, no administrator rights. Unsigned during 0.x (user decision, 2026-11-27): Windows SmartScreen
; warns on first run; the manual says how to continue.

#ifndef AppVersion
  #define AppVersion "0.0.0"
#endif
#ifndef SourceDir
  #define SourceDir "..\dist\MolForge"
#endif
#ifndef OutputDir
  #define OutputDir "..\dist"
#endif

[Setup]
AppId={{6F1C2B7E-4E9A-4A8B-9C3D-2D5E8F0A1B73}
AppName=MolForge
AppVersion={#AppVersion}
AppVerName=MolForge {#AppVersion}
AppPublisher=The MolForge authors
AppComments=Build, simulate and watch molecules in one place
DefaultDirName={localappdata}\Programs\MolForge
DefaultGroupName=MolForge
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
OutputDir={#OutputDir}
OutputBaseFilename=MolForge-{#AppVersion}-setup
SetupIconFile=..\src\molforge\gui\assets\branding\molforge.ico
UninstallDisplayIcon={app}\MolForge.exe
LicenseFile=..\LICENSE
InfoBeforeFile={#SourceDir}\_internal\THIRD_PARTY_NOTICES.txt
Compression=lzma2/max
SolidCompression=yes
WizardStyle=modern
ChangesAssociations=no
; the PATH entry (task addtopath) is announced to running programs; terminals opened afterwards see it
ChangesEnvironment=yes

[Languages]
Name: "english"; MessagesFile: "compiler:Default.isl"

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"; Flags: unchecked
Name: "addtopath"; Description: "Add MolForge to your PATH, so a terminal finds molforge-cli"; GroupDescription: "Command line:"

[Files]
Source: "{#SourceDir}\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Registry]
; the user's own PATH (no administrator rights); added once, removed again on uninstall ([Code] below)
Root: HKCU; Subkey: "Environment"; ValueType: expandsz; ValueName: "Path"; ValueData: "{olddata};{app}";   Check: NeedsAddPath(ExpandConstant('{app}')); Tasks: addtopath

[Icons]
Name: "{group}\MolForge"; Filename: "{app}\MolForge.exe"
Name: "{group}\MolForge command line"; Filename: "{cmd}"; Parameters: "/k ""{app}\molforge-cli.exe"" --help"; WorkingDir: "{userdocs}"
Name: "{group}\Uninstall MolForge"; Filename: "{uninstallexe}"
Name: "{autodesktop}\MolForge"; Filename: "{app}\MolForge.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\MolForge.exe"; Description: "{cm:LaunchProgram,MolForge}"; Flags: nowait postinstall skipifsilent

[Code]
function NeedsAddPath(Dir: string): Boolean;
var
  Paths: string;
begin
  if not RegQueryStringValue(HKCU, 'Environment', 'Path', Paths) then
    Result := True
  else
    Result := Pos(';' + Uppercase(Dir) + ';', ';' + Uppercase(Paths) + ';') = 0;
end;

procedure CurUninstallStepChanged(CurUninstallStep: TUninstallStep);
var
  Paths, Dir: string;
begin
  if CurUninstallStep <> usPostUninstall then
    exit;
  Dir := ExpandConstant('{app}');
  if not RegQueryStringValue(HKCU, 'Environment', 'Path', Paths) then
    exit;
  Paths := ';' + Paths + ';';
  StringChangeEx(Paths, ';' + Dir + ';', ';', True);
  Paths := Copy(Paths, 2, Length(Paths) - 2);
  RegWriteExpandStringValue(HKCU, 'Environment', 'Path', Paths);
end;

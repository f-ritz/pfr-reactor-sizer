#define MyAppName "PFR Designer"
#define MyAppVersion "2.0.1"
#define MyAppExeName "PFRDesigner.exe"

[Setup]
AppId={{30AC77E1-CB0E-4D1B-98C1-8DD01B297E65}
AppName={#MyAppName}
AppVersion={#MyAppVersion}
AppPublisher=Fritz Wolfram
VersionInfoCompany=Fritz Wolfram
VersionInfoVersion=2.0.1.0
VersionInfoProductName=PFR Designer
VersionInfoProductVersion=2.0.1
AppPublisherURL=https://github.com/f-ritz/pfr-reactor-sizer
AppSupportURL=https://github.com/f-ritz/pfr-reactor-sizer/issues
DefaultDirName={localappdata}\Programs\PFR Designer
DefaultGroupName=PFR Designer
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
OutputDir=output
OutputBaseFilename=PFR-Designer-Setup-x64
Compression=lzma2
SolidCompression=yes
WizardStyle=modern
SetupIconFile=..\build-assets\pfr.ico
UninstallDisplayIcon={app}\{#MyAppExeName}
LicenseFile=..\LICENSE

[Tasks]
Name: "desktopicon"; Description: "Create a desktop shortcut"; GroupDescription: "Additional shortcuts:"; Flags: unchecked

[Files]
Source: "..\dist\PFRDesigner\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs
Source: "..\README.md"; DestDir: "{app}"; Flags: ignoreversion
Source: "..\BENCHMARKS.md"; DestDir: "{app}"; Flags: ignoreversion
Source: "..\LICENSE"; DestDir: "{app}"; Flags: ignoreversion

[Icons]
Name: "{group}\PFR Designer"; Filename: "{app}\{#MyAppExeName}"
Name: "{autodesktop}\PFR Designer"; Filename: "{app}\{#MyAppExeName}"; Tasks: desktopicon

[Run]
Filename: "{app}\{#MyAppExeName}"; Description: "Launch PFR Designer"; Flags: nowait postinstall skipifsilent

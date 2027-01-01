; Inno Setup script. Expects the finished program in the folder "dist".
;   iscc /DVersion=1.0 packaging\windows.iss

#ifndef Version
#define Version "0.0"
#endif

[Setup]
AppId={{6C0B3B0E-3C57-4B57-9A51-8C7D0C0E5D31}
AppName=OpenDecay
AppVersion={#Version}
AppPublisher=OpenDecay
DefaultDirName={autopf}\OpenDecay
DefaultGroupName=OpenDecay
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
SourceDir=..
OutputDir=.
OutputBaseFilename=OpenDecay-{#Version}-windows-setup
LicenseFile=LICENSE
SetupIconFile=packaging\opendecay.ico
UninstallDisplayIcon={app}\opendecay.exe
ChangesAssociations=yes

[Tasks]
Name: desktop; Description: "Put an icon on the desktop"; Flags: unchecked

[Files]
Source: "dist\*"; DestDir: "{app}"; Flags: recursesubdirs ignoreversion

[Icons]
Name: "{group}\OpenDecay"; Filename: "{app}\opendecay.exe"
Name: "{autodesktop}\OpenDecay"; Filename: "{app}\opendecay.exe"; Tasks: desktop

[Registry]
Root: HKA; Subkey: "Software\Classes\.opendecay"; ValueType: string; ValueData: "OpenDecay.Sample"; Flags: uninsdeletevalue
Root: HKA; Subkey: "Software\Classes\OpenDecay.Sample"; ValueType: string; ValueData: "OpenDecay sample"; Flags: uninsdeletekey
Root: HKA; Subkey: "Software\Classes\OpenDecay.Sample\shell\open\command"; ValueType: string; ValueData: """{app}\opendecay.exe"" ""%1"""

[Run]
Filename: "{app}\opendecay.exe"; Description: "Start OpenDecay"; Flags: nowait postinstall skipifsilent

{ Free Pascal / Lazarus binding to the scattnlay C API (scattnlay_c.h), loaded at run time with DynLibs }
unit scattnlay_api;

{$mode objfpc}{$H+}

interface

uses
  DynLibs, SysUtils;

const
{$ifdef Windows}
  ScattnlayLibraryName = 'scattnlay.' + SharedSuffix;
{$else}
  ScattnlayLibraryName = 'libscattnlay.' + SharedSuffix;
{$endif}

  // Error codes
  SCATTNLAY_OK = 0;
  SCATTNLAY_E_ARGUMENT = -1;
  SCATTNLAY_E_BUFFER = -2;
  SCATTNLAY_E_COMPUTE = -4;
  SCATTNLAY_E_INTERNAL = -5;

  // Indices of the efficiencies in q[] and in the rows of scattnlay_spectrum
  SCATTNLAY_QEXT = 0;
  SCATTNLAY_QSCA = 1;
  SCATTNLAY_QABS = 2;
  SCATTNLAY_QBK = 3;
  SCATTNLAY_QPR = 4;
  SCATTNLAY_G = 5;
  SCATTNLAY_ALBEDO = 6;
  SCATTNLAY_NQ = 7;

  // Multipole selection for scattnlay_field
  SCATTNLAY_MODE_ALL = -1;
  SCATTNLAY_MODE_ELECTRIC = 0;
  SCATTNLAY_MODE_MAGNETIC = 1;

type
  EScattnlayError = class(Exception)
  public
    Code: LongInt;
  end;

var
  scattnlay_version: function: PChar; cdecl;
  scattnlay_last_error: function: PChar; cdecl;
  scattnlay_set_num_threads: procedure(n: LongInt); cdecl;
  scattnlay_mie: function(L: LongInt; x, m: PDouble; pec_layer, nmax, n_theta: LongInt; theta, q, S1, S2: PDouble;
    terms: PLongInt): LongInt; cdecl;
  scattnlay_coefficients: function(L: LongInt; x, m: PDouble; pec_layer, nmax, capacity: LongInt; an, bn: PDouble;
    terms: PLongInt): LongInt; cdecl;
  scattnlay_field: function(L: LongInt; x, m: PDouble; pec_layer, nmax, mode_n, mode_type, n_points: LongInt;
    xp, yp, zp, E, H: PDouble; terms: PLongInt): LongInt; cdecl;
  scattnlay_spectrum: function(n_lambda: LongInt; lambda: PDouble; L: LongInt; r, n_layers: PDouble; n_host: Double;
    pec_layer: LongInt; out_: PDouble): LongInt; cdecl;

// Loads the library and resolves all entry points; returns False and fills ErrorMsg on failure
function LoadScattnlay(const LibName: string; out ErrorMsg: string): Boolean;
function LoadScattnlay(const LibName: string = ScattnlayLibraryName): Boolean;
procedure UnloadScattnlay;
function ScattnlayLoaded: Boolean;
// Raises EScattnlayError with the library message when Code is not SCATTNLAY_OK
procedure ScattnlayCheck(Code: LongInt);

implementation

var
  ScattnlayLib: TLibHandle = NilHandle;

function LoadScattnlay(const LibName: string; out ErrorMsg: string): Boolean;

  function Bind(var Proc; const Name: string): Boolean;
  begin
    Pointer(Proc) := GetProcedureAddress(ScattnlayLib, Name);
    Result := Pointer(Proc) <> nil;
    if not Result then
      ErrorMsg := Format('Entry point ''%s'' not found in ''%s''', [Name, LibName]);
  end;

begin
  ErrorMsg := '';
  if ScattnlayLib <> NilHandle then
    Exit(True);
  ScattnlayLib := SafeLoadLibrary(LibName);
  if ScattnlayLib = NilHandle then
  begin
    ErrorMsg := Format('Error loading dynamic library ''%s''', [LibName]);
    Exit(False);
  end;
  Result := Bind(scattnlay_version, 'scattnlay_version') and Bind(scattnlay_last_error, 'scattnlay_last_error') and
    Bind(scattnlay_set_num_threads, 'scattnlay_set_num_threads') and Bind(scattnlay_mie, 'scattnlay_mie') and
    Bind(scattnlay_coefficients, 'scattnlay_coefficients') and Bind(scattnlay_field, 'scattnlay_field') and
    Bind(scattnlay_spectrum, 'scattnlay_spectrum');
  if not Result then
    UnloadScattnlay;
end;

function LoadScattnlay(const LibName: string): Boolean;
var
  Msg: string;
begin
  Result := LoadScattnlay(LibName, Msg);
end;

procedure UnloadScattnlay;
begin
  if ScattnlayLib <> NilHandle then
    FreeLibrary(ScattnlayLib);
  ScattnlayLib := NilHandle;
end;

function ScattnlayLoaded: Boolean;
begin
  Result := ScattnlayLib <> NilHandle;
end;

procedure ScattnlayCheck(Code: LongInt);
var
  E: EScattnlayError;
begin
  if Code = SCATTNLAY_OK then
    Exit;
  E := EScattnlayError.CreateFmt('scattnlay error %d: %s', [Code, string(scattnlay_last_error())]);
  E.Code := Code;
  raise E;
end;

finalization
  UnloadScattnlay;

end.

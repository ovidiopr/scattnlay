{ Console test of scattnlay_api: sphere x = 5, m = 1.5+0.02i and a core-shell, checked against scattnlay 2.4 (PyPI) }
program test_scattnlay;

{$mode objfpc}{$H+}

uses
  SysUtils, Math, scattnlay_api;

var
  Failures: Integer = 0;

procedure CheckRel(const What: string; Got, Expected, Tol: Double);
var
  E: Double;
begin
  E := Abs(Got / Expected - 1.0);
  WriteLn(Format('%-12s %.15g  (ref. %.15g, rel. err. %.1e)', [What, Got, Expected, E]));
  if not (E < Tol) then
    Inc(Failures);
end;

const
  X1: array[0..0] of Double = (5.0);
  M1: array[0..1] of Double = (1.5, 0.02);
  X2: array[0..1] of Double = (1.0, 2.0);
  M2: array[0..3] of Double = (1.5, 0.1, 2.0, 0.01);
  Lambda: array[0..2] of Double = (400.0, 550.0, 700.0);
  R: array[0..1] of Double = (40.0, 60.0);
  NHost = 1.33;

var
  Msg: string;
  Q: array[0..SCATTNLAY_NQ - 1] of Double;
  Theta: array[0..1] of Double;
  S1, S2: array[0..3] of Double;
  Xp, Yp, Zp: Double;
  E, H: array[0..5] of Double;
  An, Bn: array of Double;
  NL, Spec: array of Double;
  Terms, I, Rc: LongInt;
  K0: Double;
  X: array[0..1] of Double;
  M: array[0..3] of Double;

begin
  // Mask FPU exceptions as Lazarus applications should do around C/C++ libraries
  SetExceptionMask([exInvalidOp, exDenormalized, exZeroDivide, exOverflow, exUnderflow, exPrecision]);
  if not LoadScattnlay(ScattnlayLibraryName, Msg) then
  begin
    WriteLn(Msg);
    Halt(2);
  end;
  WriteLn('scattnlay ', scattnlay_version());

  Theta[0] := 0.0;
  Theta[1] := Pi / 2;
  ScattnlayCheck(scattnlay_mie(1, @X1[0], @M1[0], -1, -1, 2, @Theta[0], @Q[0], @S1[0], @S2[0], @Terms));
  WriteLn('terms = ', Terms);
  CheckRel('Qext', Q[SCATTNLAY_QEXT], 3.717510792771705, 1e-10);
  CheckRel('Qsca', Q[SCATTNLAY_QSCA], 3.2461958734506258, 1e-10);
  CheckRel('Qabs', Q[SCATTNLAY_QABS], 0.47131491932107927, 1e-10);
  CheckRel('g', Q[SCATTNLAY_G], 0.75138871042835453, 1e-10);
  CheckRel('Re S1(90)', S1[2], 1.6885947941965818, 1e-10);
  CheckRel('Im S2(90)', S2[3], -0.12983543389327046, 1e-10);

  SetLength(An, 2 * Terms);
  SetLength(Bn, 2 * Terms);
  ScattnlayCheck(scattnlay_coefficients(1, @X1[0], @M1[0], -1, -1, Terms, @An[0], @Bn[0], @Terms));
  CheckRel('Re a1', An[0], 0.51835854998649555, 1e-10);

  Xp := 0.0;
  Yp := 0.0;
  Zp := 7.0;
  ScattnlayCheck(scattnlay_field(1, @X1[0], @M1[0], -1, -1, -1, SCATTNLAY_MODE_ALL, 1, @Xp, @Yp, @Zp, @E[0], @H[0], nil));
  CheckRel('Re Ex', E[0], -2.1567271903034873, 1e-9);
  CheckRel('Im Ex', E[1], -1.6788946670033837, 1e-9);

  ScattnlayCheck(scattnlay_mie(2, @X2[0], @M2[0], -1, -1, 0, nil, @Q[0], nil, nil, nil));
  CheckRel('Qext (c-s)', Q[SCATTNLAY_QEXT], 4.1814517841420473, 1e-10);

  SetLength(NL, 4 * Length(Lambda));
  for I := 0 to High(Lambda) do
    Move(M2[0], NL[4 * I], 4 * SizeOf(Double));
  SetLength(Spec, SCATTNLAY_NQ * Length(Lambda));
  ScattnlayCheck(scattnlay_spectrum(Length(Lambda), @Lambda[0], 2, @R[0], @NL[0], NHost, -1, @Spec[0]));
  for I := 0 to High(Lambda) do
  begin
    K0 := 2 * Pi * NHost / Lambda[I];
    X[0] := K0 * R[0];
    X[1] := K0 * R[1];
    M[0] := M2[0] / NHost;
    M[1] := M2[1] / NHost;
    M[2] := M2[2] / NHost;
    M[3] := M2[3] / NHost;
    ScattnlayCheck(scattnlay_mie(2, @X[0], @M[0], -1, -1, 0, nil, @Q[0], nil, nil, nil));
    CheckRel(Format('Qext(%g)', [Lambda[I]]), Spec[SCATTNLAY_NQ * I + SCATTNLAY_QEXT], Q[SCATTNLAY_QEXT], 1e-14);
  end;

  X[0] := 2.0;
  X[1] := 1.0;
  Rc := scattnlay_mie(2, @X[0], @M2[0], -1, -1, 0, nil, @Q[0], nil, nil, nil);
  WriteLn('Error path: ', Rc, ' ', scattnlay_last_error());
  if Rc <> SCATTNLAY_E_ARGUMENT then
    Inc(Failures);
  try
    ScattnlayCheck(Rc);
    Inc(Failures);
  except
    on Ex: EScattnlayError do
      WriteLn('Caught EScattnlayError, code ', Ex.Code);
  end;

  if Failures = 0 then
    WriteLn('ALL OK')
  else
    WriteLn(Failures, ' FAILURES');
  Halt(Ord(Failures > 0));
end.

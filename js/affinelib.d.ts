export type Vec3 = [number, number, number];
export type Vec4 = [number, number, number, number];
export type Vec6 = [number, number, number, number, number, number];
export type Vec12 = [
  number, number, number, number, number, number,
  number, number, number, number, number, number
];
export type Mat3 = number[][];
export type Mat4 = number[][];
export type Convention = "col" | "row";
export type BlendMode = "sse" | "srl" | "frechet_srl" | "quat_linear" | "linear";
export type PolarMethod = "param" | "higham" | "svd";

export function eye(n: number): number[][];
export function zeros(r: number, c: number): number[][];
export function cloneMat(M: number[][]): number[][];
export function transpose(M: number[][]): number[][];
export function matAdd(A: number[][], B: number[][]): number[][];
export function matSub(A: number[][], B: number[][]): number[][];
export function matScale(A: number[][], s: number): number[][];
export function matMul(A: number[][], B: number[][]): number[][];
export function matVec(A: number[][], v: number[]): number[];
export function matTVec(A: number[][], v: number[]): number[];
export function frobNorm(A: number[][]): number;
export function vecDot(a: number[], b: number[]): number;
export function vecNorm(a: number[]): number;
export function det3(A: Mat3): number;
export function inv3(A: Mat3): Mat3;

export function fromFlatColumnMajor(flat: ArrayLike<number>): Mat4;
export function toFlatColumnMajor(M: Mat4): Float64Array;

export function pad(m: Mat3, t: Vec3, br?: number, convention?: Convention): Mat4;
export function linearPart(M: Mat4): Mat3;
export function transPart(M: Mat4, convention?: Convention): Vec3;
export function transformPoint(M: Mat4, p: Vec3, convention?: Convention): Vec3;

export function hatSO(w: Vec3): Mat3;
export function veeSO(X: Mat3): Vec3;
export function veeSym(S: Mat3): Vec6;
export function hatSym(v: Vec6): Mat3;

export function jacobiEigenSym3(M: Mat3, maxSweeps?: number): { eigenvalues: Vec3; eigenvectors: Mat3 };

export function expSO(X: Mat3): Mat3;
export function logSO(R: Mat3): Mat3;
export function logSOc(R: Mat3, P?: Mat3 | null): Mat3;

export function expSE(xi: Mat4, convention?: Convention): Mat4;
export function logSE(SE: Mat4, convention?: Convention): Mat4;
export function logSEc(SE: Mat4, P?: Mat4 | null, convention?: Convention): Mat4;

export function expSym(M: Mat3, eOpt?: Vec3 | null): Mat3;
export function logSym(M: Mat3): Mat3;

export function parametriseGL(A: Mat3, convention?: Convention): { logS: Mat3; R: Mat3 };
export function polar(A: Mat3, method?: PolarMethod, convention?: Convention, maxIter?: number): { S: Mat3; R: Mat3 };
export function parametriseAff(
  M: Mat4,
  mode?: "sse" | "srl",
  convention?: Convention,
  prevLogSE?: Mat4 | null,
  prevLogR?: Mat3 | null
): Vec12;
export function unparametriseAff(vec12: Vec12, mode?: "sse" | "srl", convention?: Convention): Mat4;

export function frechetSO(Rs: Mat3[], weights: number[], maxStep?: number, complementIdentity?: boolean): Mat3;
export function frechetSym(Ss: Mat3[], weights: number[], maxStep?: number, complementIdentity?: boolean): Mat3;
export function blendQuat(quatsXYZW: Vec4[], weights: number[]): Vec4;
export function blendAff(
  affs: Mat4[],
  weights: number[],
  mode?: BlendMode,
  convention?: Convention,
  consistentRotation?: boolean
): Mat4;
export function lerpAff(
  M0: Mat4,
  M1: Mat4,
  t: number,
  mode?: BlendMode,
  convention?: Convention,
  consistentRotation?: boolean
): Mat4;

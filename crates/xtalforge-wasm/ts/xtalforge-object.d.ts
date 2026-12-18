// Typed object API for the xtalforge WASM package (Task 12.3.2).
// The legacy text/dict exports are documented as deprecated and keep their
// generated loose signatures until 2.0; this interface file is fully typed.

export interface StructureSummary {
  name: string;
  formula: string;
  hall: string;
  n_sites: number;
  n_atoms: number;
  volume: number;
  density: number;
  total_charge: number;
  is_p1: boolean;
  warnings: StructureWarning[];
}

export interface StructureWarning {
  code: string;
  message: string;
  atoms: number[];
  fields: string[];
  hint?: string;
}

export interface SceneBuffers {
  positions: Float64Array;
  radii: Float32Array;
  colors: Uint8Array;
  bond_positions: Float64Array;
  bond_colors: Uint8Array;
  cell_edges: Float64Array;
}

export interface PxrdBuffers {
  two_theta: Float64Array;
  intensity: Float64Array;
}

export interface MeshBuffers {
  vertices: Float64Array;
  normals: Float64Array;
  indices: Uint32Array;
}

export interface BondEntry {
  i: number;
  j: number;
  image: [number, number, number];
  distance: number;
  order: number;
  explicit: boolean;
}

export interface RingEntry {
  size: number;
  atoms: number[];
}

export interface GroupEntry {
  kind: string;
  atoms: number[];
}

export interface NeighborEntry {
  i: number;
  j: number;
  image: [number, number, number];
  distance: number;
}

export interface WyckoffEntry {
  atom: number;
  element: string;
  label: string;
  letter: string;
  multiplicity: number;
  site_symmetry: string;
  coordinates: string;
}

export interface BrillouinZone {
  vertices: [number, number, number][];
  faces: number[][];
  edges: [number, number][];
}

export interface ToleranceRange {
  min: number;
  max: number;
  number: number;
  hall_number: number;
  hm_symbol: string;
}

export interface KpathData {
  bravais: string;
  special_points: Record<string, [number, number, number]>;
  path: [string, string][];
  vertices: { label: string; cartesian: [number, number, number]; distance: number }[];
}

export interface PorosityData {
  cell_volume: number;
  accessible_volume: number;
  pore_volume: number;
  surface_area: number;
  largest_included_diameter: number;
  probe_occupiable_volume: number;
  pov_per_mass: number;
  accessible_surface_area: number;
  asa_per_mass: number;
  percolating_directions: boolean[];
  pore_limiting_diameter: number;
  pore_limiting_diameter_voxel: number;
  di: number;
  df: number;
  dif: number;
  mc_accessible_surface_area: number;
  mc_asa_per_mass: number;
  mc_accessible_volume: number;
  mc_probe_occupiable_volume: number;
  mc_pov_per_mass: number;
  zeo_channel_dimension: number;
}

export interface PxrdPatternData {
  reflections: {
    hkl: [number, number, number];
    d: number;
    two_theta: number;
    multiplicity: number;
    intensity: number;
  }[];
  points: [number, number][];
}

export interface StructureHandle {
  readonly formula: string;
  readonly nSites: number;
  readonly nAtoms: number;
  readonly positions: Float64Array;
  readonly fracPositions: Float64Array;
  readonly cell: Float64Array;
  readonly numbers: Uint8Array;
  toJson(): string;
  toCif(): string;
  toPoscar(): string;
  toSummary(): StructureSummary;
  supercell(na: number, nb: number, nc: number): StructureHandle;
  slab(h: number, k: number, l: number, layers: number, vacuum: number): StructureHandle;
  p1(): StructureHandle;
  detectSymmetry(symprec: number, angleTolerance?: number): string;
  pxrd(): string;
  ffEnergy(engine?: string): number;
  addHydrogens(distance: number): StructureHandle;
  setPositions(positions: Float64Array): StructureHandle;
  bonds(): BondEntry[];
  rings(maxSize: number): RingEntry[];
  groups(): GroupEntry[];
  neighbors(cutoff: number): NeighborEntry[];
  distance(i: number, j: number): number;
  angle(i: number, j: number, k: number): number;
  torsion(i: number, j: number, k: number, l: number): number;
  wyckoff(symprec: number): WyckoffEntry[];
  brillouinZone(): BrillouinZone;
  toleranceLadder(): ToleranceRange[];
  diagnose(symbol: string): {
    max_displacement: number;
    mean_displacement: number;
    atoms: { atom: number; element: string; displacement: number }[];
  };
  kpath(): KpathData;
  porosity(spacing: number, probe: number): PorosityData;
  pxrdPattern(radiation: string, maxTwoTheta: number, step: number): PxrdPatternData;
  sceneData(style: string, scale: number): Record<string, unknown>;
  writeFormat(format: string): string;
  meshStl(style: string, scale: number): string;
  asymmetrize(symprec: number): StructureHandle;
  standardize(symprec: number): StructureHandle;
  primitive(symprec: number): StructureHandle;
  reduceStructure(algorithm: string): StructureHandle;
  matchStructure(other: StructureHandle, optionsJson: string): string;
  deformStructure(optionsJson: string): StructureHandle;
  voronoiJson(cutoff: number): string;
  radialDistributionJson(rMax: number, binWidth: number, smoothing: number): string;
  wulffJson(optionsJson: string): string;
  elasticTensorJson(strain: number, optionsJson: string): string;
  ffCharges(method: string, totalCharge: number): { per_atom: number[]; total: number; iterations: number };
  ffTypes(): { atom: number; type: string; reason: string }[];
  ffOptimize(
    minimizer: string,
    maxSteps: number,
    forceTolerance: number,
    cell: boolean,
    engine?: string,
  ): StructureHandle;
  ffVibrations(step: number, engine?: string): {
    frequencies: number[];
    imaginary: number[];
    zero_modes: number[];
  };
  mofCheckJson(): string;
  mofPoresJson(spacing: number, probe: number): string;
  mofMofidJson(): string;
  mofDeconstructJson(): string;
  free(): void;
}

export interface StructureConstructor {
  fromText(text: string, formatHint: string): StructureHandle;
  fromCif(text: string): StructureHandle;
}

export function sceneBuffers(text: string, formatHint: string): SceneBuffers;
export function pxrdBuffers(text: string, formatHint: string): PxrdBuffers;
export function meshBuffers(text: string, formatHint: string): MeshBuffers;

export function fetch_optimade(url: string): Promise<string>;
export function fetch_cod(id: string): Promise<string>;

export function mesh_obj(text: string, style: string, scale: number): string;
export function mesh_gltf(text: string, style: string, scale: number): string;

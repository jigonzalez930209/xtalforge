<script setup lang="ts">
import { computed, onBeforeUnmount, onMounted, ref, shallowRef } from 'vue'
import { SceneRenderer } from '../playground/scene'
import { SAMPLES, TABS, loadSampleText } from '../playground/samples'
import {
  errorText,
  inspect,
  loadWasm,
  sceneStats,
  type Inspection,
  type SceneStats,
} from '../playground/wasm'
import PlaygroundStructurePanel from './PlaygroundStructurePanel.vue'
import PlaygroundSymmetryPanel from './PlaygroundSymmetryPanel.vue'
import PlaygroundAnalysisPanel from './PlaygroundAnalysisPanel.vue'
import PlaygroundPowderPanel from './PlaygroundPowderPanel.vue'
import PlaygroundForcefieldPanel from './PlaygroundForcefieldPanel.vue'
import PlaygroundMofPanel from './PlaygroundMofPanel.vue'
import PlaygroundExportPanel from './PlaygroundExportPanel.vue'
import PlaygroundTourPanel from './PlaygroundTourPanel.vue'
import PlaygroundFeaturesPanel from './PlaygroundFeaturesPanel.vue'
import { runOperation } from '../playground/operations'
import type { TourStep } from '../playground/tour'
type Measure = { kind: string; value: number; indices: number[] }
const host = ref<HTMLElement | null>(null)
const viewer = ref<HTMLElement | null>(null)
const wasmModule = shallowRef<any>(null)
const structure = shallowRef<any>(null)
const baseStructure = shallowRef<any>(null)
const ready = ref(false)
const busy = ref(false)
const error = ref('')
const text = ref('')
const label = ref('Silicon')
const baseLabel = ref('Silicon')
const selected = ref('Si')
const tab = ref('tour')
const tourIndex = ref(-1)
const inspection = ref<Inspection | null>(null)
const scene = ref<SceneStats | null>(null)
const selection = ref<number[]>([])
const measure = ref<Measure | null>(null)
const zone = ref<any | null>(null)
const brillouin = ref(false)
const fullscreen = ref(false)
const style = ref('ball-stick')
const scale = ref(1)
const showCell = ref(true)
const showAxes = ref(true)
const autoRotate = ref(false)
let renderer: SceneRenderer | null = null
const summary = computed(() => inspection.value?.summary)
function applyVisibility() {
  renderer?.setCellVisible(showCell.value)
  renderer?.setAxesVisible(showAxes.value)
  renderer?.setAutoRotate(autoRotate.value)
}
function renderScene() {
  if (!structure.value || !renderer) return
  try {
    const stats = sceneStats(structure.value, style.value, Number(scale.value))
    scene.value = stats
    renderer.setScene(stats.data)
    applyVisibility()
    error.value = ''
  } catch (caught) {
    error.value = errorText(caught)
  }
}
function resetInspection() {
  selection.value = []
  measure.value = null
  zone.value = null
  brillouin.value = false
  renderer?.setSelection([])
  renderer?.hideBrillouin()
}
function loadStructure(handle: any, name: string, keepBase = false) {
  busy.value = true
  error.value = ''
  try {
    structure.value = handle
    text.value = handle.to_cif()
    if (!keepBase) {
      baseStructure.value = handle
      baseLabel.value = name
    }
    label.value = name
    inspection.value = inspect(handle)
    if (inspection.value.error) throw new Error(inspection.value.error)
    resetInspection()
    renderScene()
  } catch (caught) {
    error.value = errorText(caught)
    inspection.value = null
    scene.value = null
  } finally {
    busy.value = false
  }
}
async function loadText(next: any, name: string, keepBase = false) {
  try {
    const handle =
      typeof next === 'string' ? wasmModule.value.Structure.fromText(next, '') : next
    loadStructure(handle, name, keepBase)
  } catch (caught) {
    error.value = errorText(caught)
    inspection.value = null
    scene.value = null
  }
}
async function loadSample(id: string) {
  const sample = SAMPLES.find((item) => item.id === id)
  if (!sample) return
  selected.value = id
  busy.value = true
  try {
    const contents = await loadSampleText(sample)
    await loadText(contents, sample.label)
  } catch (caught) {
    error.value = errorText(caught)
  } finally {
    busy.value = false
  }
}
async function restore() {
  if (baseStructure.value) loadStructure(baseStructure.value, baseLabel.value, true)
}
async function run(name: string, params: Record<string, any> = {}) {
  if (!wasmModule.value || !structure.value) return
  busy.value = true
  error.value = ''
  try {
    const result = runOperation(wasmModule.value, structure.value, name, params)
    selected.value = ''
    loadStructure(result, name, true)
  } catch (caught) {
    error.value = errorText(caught)
  } finally {
    busy.value = false
  }
}
async function tourStep(step: TourStep, index: number) {
  tourIndex.value = index
  if (step.sample && (step.sample !== selected.value || structure.value !== baseStructure.value || step.operation)) {
    await loadSample(step.sample)
  }
  if (step.operation) await run(step.operation, step.params ?? {})
  const nextStyle = step.style ?? 'ball-stick'
  if (nextStyle !== style.value || (step.scale ?? 1) !== scale.value) {
    style.value = nextStyle
    scale.value = step.scale ?? 1
    renderScene()
  }
  renderer?.resetView()
  if (step.view) renderer?.setView(step.view)
  if (Boolean(step.brillouin) !== brillouin.value) toggleBrillouin()
  selectAtoms(step.select ?? [])
  if (step.tab) tab.value = step.tab
}
function toggleBrillouin() {
  if (!structure.value || !renderer) return
  if (brillouin.value) {
    renderer.hideBrillouin()
    brillouin.value = false
    return
  }
  try {
    zone.value = structure.value.brillouinZone()
    renderer.showBrillouin(zone.value.vertices, zone.value.faces)
    brillouin.value = true
    error.value = ''
  } catch (caught) {
    error.value = errorText(caught)
  }
}
function updateMeasure() {
  renderer?.setSelection(selection.value)
  measure.value = null
  if (!structure.value) return
  const handle = structure.value
  const [i, j, k, l] = selection.value
  try {
    if (selection.value.length === 2) {
      measure.value = {
        kind: 'distance (Å)',
        value: handle.distance(i, j),
        indices: [...selection.value],
      }
    } else if (selection.value.length === 3) {
      measure.value = {
        kind: 'angle (deg)',
        value: handle.angle(i, j, k),
        indices: [...selection.value],
      }
    } else if (selection.value.length === 4) {
      measure.value = {
        kind: 'torsion (deg)',
        value: handle.torsion(i, j, k, l),
        indices: [...selection.value],
      }
    }
  } catch (caught) {
    error.value = errorText(caught)
  }
}
function onCanvasClick(event: MouseEvent) {
  if (!renderer || brillouin.value) return
  const index = renderer.pick(event.clientX, event.clientY)
  if (index === null) return
  const position = selection.value.indexOf(index)
  if (position >= 0) {
    selection.value.splice(position, 1)
  } else {
    if (selection.value.length >= 4) selection.value.shift()
    selection.value.push(index)
  }
  updateMeasure()
}
function selectAtoms(indices: number[]) {
  selection.value = indices.slice(0, 4)
  updateMeasure()
}
function download(name: string, contents: string, type: string) {
  const blob = new Blob([contents], { type })
  const link = document.createElement('a')
  link.href = URL.createObjectURL(blob)
  link.download = name
  link.click()
  URL.revokeObjectURL(link.href)
}

function exportAs(kind: string) {
  if (!structure.value) return
  const handle = structure.value
  const base = summary.value?.name ?? 'structure'
  try {
    if (kind === 'cif') download(`${base}.cif`, handle.to_cif(), 'chemical/x-cif')
    if (kind === 'poscar') download(`${base}.poscar`, handle.writeFormat('poscar'), 'text/plain')
    if (kind === 'xyz') download(`${base}.xyz`, handle.writeFormat('xyz'), 'text/plain')
    if (kind === 'stl') download(`${base}.stl`, handle.meshStl(style.value, Number(scale.value)), 'model/stl')
    if (kind === 'scene') download(`${base}-scene.json`, JSON.stringify(scene.value?.data ?? {}, null, 2), 'application/json')
    if (kind === 'png' && renderer) {
      const link = document.createElement('a')
      link.href = renderer.snapshot()
      link.download = `${base}.png`
      link.click()
    }
    error.value = ''
  } catch (caught) {
    error.value = errorText(caught)
  }
}

async function toggleFullscreen() {
  try {
    if (document.fullscreenElement) await document.exitFullscreen()
    else await viewer.value?.requestFullscreen()
  } catch (caught) {
    error.value = errorText(caught)
  }
}

function state() {
  return {
    label: label.value,
    text: text.value,
    summary: summary.value,
    bonds: inspection.value?.bondsCount ?? 0,
    ringStats: inspection.value?.ringStats ?? [],
    symmetry: inspection.value?.symmetry,
    wyckoff: inspection.value?.wyckoff.map((entry: any) => entry.letter) ?? [],
    wyckoffOrbits: orbitMultiplicities(),
    wyckoffAtoms: inspection.value?.wyckoff.map((entry: any) => Number(entry.multiplicity)) ?? [],
    scene: scene.value
      ? {
          atoms: scene.value.atoms,
          bonds: scene.value.bonds,
          cell_edges: scene.value.cellEdges,
        }
      : null,
    atomPositions:
      scene.value?.data.atoms.map((atom) => ({
        element: atom.element,
        position: atom.position,
      })) ?? [],
    bondDistances:
      inspection.value?.bonds.map((bond: any) => Number(bond.distance)) ?? [],
    cellEdges: scene.value?.data.cell_edges ?? [],
    projected: renderer?.projectAtoms() ?? [],
    selection: selection.value,
    measure: measure.value,
    brillouin: brillouin.value,
    zone: zone.value
      ? {
          vertices: zone.value.vertices.length,
          faces: zone.value.faces.length,
          edges: zone.value.edges.length,
        }
      : null,
    base: baseStructure.value?.to_cif() ?? '',
  }
}

function orbitMultiplicities(): number[] {
  const seen = new Set<string>()
  const values: number[] = []
  for (const entry of inspection.value?.wyckoff ?? []) {
    const key = `${entry.label}|${entry.letter}`
    if (seen.has(key)) continue
    seen.add(key)
    values.push(Number(entry.multiplicity))
  }
  return values
}

onMounted(async () => {
  if (!host.value) return
  renderer = new SceneRenderer(host.value)
  document.addEventListener('fullscreenchange', () => {
    fullscreen.value = document.fullscreenElement === viewer.value
  })
  try {
    const module = await loadWasm()
    wasmModule.value = module
    ready.value = true
    const params = new URLSearchParams(window.location.search)
    await loadSample(params.get('sample') ?? 'Si')
  } catch (caught) {
    error.value = errorText(caught)
  }
  ;(window as any).__xf = {
    ready: true,
    loadText: async (contents: string, name = 'custom') => {
      await loadText(contents, name)
      return state()
    },
    loadSample: async (id: string) => {
      await loadSample(id)
      return state()
    },
    operation: async (name: string, params: Record<string, any> = {}) => {
      await run(name, params)
      return state()
    },
    setView: (options: { azimuth?: number; elevation?: number; zoom?: number }) => renderer?.setView(options),
    setStyle: (next: string, nextScale = 1) => {
      style.value = next
      scale.value = nextScale
      renderScene()
      return state()
    },
    setVisibility: (options: { cell?: boolean; axes?: boolean; rotate?: boolean }) => {
      if (options.cell !== undefined) showCell.value = options.cell
      if (options.axes !== undefined) showAxes.value = options.axes
      if (options.rotate !== undefined) autoRotate.value = options.rotate
      applyVisibility()
    },
    selectAtoms,
    tourStep: async (id: string) => {
      const { TOUR } = await import('../playground/tour')
      const index = TOUR.findIndex((step) => step.id === id)
      if (index >= 0) await tourStep(TOUR[index], index)
      return { ...state(), tab: tab.value }
    },
    toggleBrillouin,
    brillouinZone: () => structure.value.brillouinZone(),
    pxrd: (radiation = 'cu-ka') => {
      return structure.value.pxrdPattern(radiation, 60, 0.02)
    },
    state,
    screenshot: () => renderer?.snapshot() ?? '',
  }
})

onBeforeUnmount(() => {
  renderer?.dispose()
  renderer = null
  delete (window as any).__xf
})
</script>

<template>
  <div class="playground">
    <div class="toolbar">
      <label>
        Sample
        <select v-model="selected" :disabled="!ready || busy" @change="loadSample(selected)">
          <option value="" disabled>Built or transformed</option>
          <option v-for="sample in SAMPLES" :key="sample.id" :value="sample.id">{{ sample.label }}</option>
        </select>
      </label>
      <button :disabled="!ready || busy" @click="restore">Restore input</button>
      <span class="status">{{ ready ? (busy ? 'Working…' : label) : 'Loading the WebAssembly module…' }}</span>
      <button v-if="!fullscreen" :disabled="!ready" @click="toggleFullscreen">Fullscreen</button>
    </div>
    <p v-if="error" class="error">{{ error }}</p>

    <div class="layout">
      <div ref="viewer" class="viewer">
        <div ref="host" class="canvas-host" @click="onCanvasClick" />
        <div class="view-controls">
          <label>
            Style
            <select v-model="style" :disabled="!ready" @change="renderScene">
              <option value="ball-stick">Ball and stick</option>
              <option value="space-fill">Space fill</option>
              <option value="wireframe">Wireframe</option>
              <option value="sticks">Sticks</option>
            </select>
          </label>
          <label>
            Scale
            <input v-model.number="scale" type="range" min="0.2" max="2.5" step="0.1" @change="renderScene" />
          </label>
          <label class="check"><input v-model="showCell" type="checkbox" @change="applyVisibility" /> Cell</label>
          <label class="check"><input v-model="showAxes" type="checkbox" @change="applyVisibility" /> Axes</label>
          <label class="check"><input v-model="autoRotate" type="checkbox" @change="applyVisibility" /> Rotate</label>
          <button :disabled="!ready" @click="renderer?.resetView()">Reset view</button>
          <button v-if="fullscreen" :disabled="!ready" @click="toggleFullscreen">Exit fullscreen</button>
        </div>
        <p class="hint canvas-hint">
          Click atoms to measure distance, angle or torsion. {{ brillouin ? 'Brillouin zone shown.' : '' }}
        </p>
      </div>
      <aside class="panel">
        <nav class="tabs">
          <button
            v-for="[id, title] in TABS"
            :key="id"
            :class="{ active: tab === id }"
            @click="tab = id"
          >{{ title }}</button>
        </nav>
        <PlaygroundTourPanel
          v-if="tab === 'tour'"
          :busy="busy"
          :current="tourIndex"
          @step="tourStep"
        />
        <PlaygroundStructurePanel
          v-else-if="tab === 'structure'"
          :wasm="wasmModule"
          :structure="structure"
          :text="text"
          :inspection="inspection"
          :scene="scene"
          :busy="busy"
          :label="label"
          @operation="run"
          @apply="(contents, name) => loadText(contents, name)"
          @restore="restore"
        />
        <PlaygroundSymmetryPanel
          v-else-if="tab === 'symmetry'"
          :structure="structure"
          :inspection="inspection"
          :zone="zone"
          :brillouin="brillouin"
          :busy="busy"
          @toggle-brillouin="toggleBrillouin"
        />
        <PlaygroundAnalysisPanel
          v-else-if="tab === 'analysis'"
          :structure="structure"
          :inspection="inspection"
          :selection="selection"
          :measure="measure"
          :busy="busy"
          @apply="(contents, name) => loadText(contents, name)"
          @clear-selection="selectAtoms([])"
        />
        <PlaygroundPowderPanel
          v-else-if="tab === 'powder'"
          :wasm="wasmModule"
          :structure="structure"
          :busy="busy"
        />
        <PlaygroundForcefieldPanel
          v-else-if="tab === 'forcefield'"
          :structure="structure"
          :busy="busy"
          @apply="(contents, name) => loadText(contents, name)"
        />
        <PlaygroundMofPanel v-else-if="tab === 'mof'" :structure="structure" :busy="busy" />
        <PlaygroundFeaturesPanel v-else-if="tab === 'features'" :wasm="wasmModule" :structure="structure" :busy="busy" @apply="(contents, name) => loadText(contents, name)" />
        <PlaygroundExportPanel
          v-else
          :summary="summary"
          :scene="scene"
          :label="label"
          :text="text"
          :busy="busy"
          @download="exportAs"
        />
      </aside>
    </div>
  </div>
</template>
<style src="../playground/playground.css"></style>

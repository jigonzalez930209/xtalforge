<script setup lang="ts">
import { computed, ref } from 'vue'

const props = defineProps<{ structure: any; busy: boolean }>()
const cutoff = ref(6.0)
const report = ref<any | null>(null)
const error = ref('')

const summary = computed(() => {
  const cells = report.value?.cells ?? []
  if (!cells.length) return null
  const volumes = cells.map((cell: any) => Number(cell.volume))
  const total = volumes.reduce((sum: number, value: number) => sum + value, 0)
  const mean = total / volumes.length
  const first = cells[0]
  return {
    cells: cells.length,
    total,
    mean,
    min: Math.min(...volumes),
    max: Math.max(...volumes),
    faces: first.neighbors?.length ?? 0,
    solidAngle: (first.neighbors ?? []).reduce(
      (sum: number, neighbor: any) => sum + Number(neighbor.solid_angle),
      0,
    ),
  }
})

function compute() {
  try {
    report.value = JSON.parse(props.structure.voronoiJson(Number(cutoff.value)))
    error.value = ''
  } catch (caught: any) {
    error.value = caught?.code ? `${caught.code}: ${caught.message}` : String(caught?.message ?? caught)
    report.value = null
  }
}
</script>

<template>
  <details open>
    <summary>Voronoi cells</summary>
    <div class="row">
      <label>cutoff (Å)<input v-model.number="cutoff" type="number" min="1" step="0.5" /></label>
      <button :disabled="busy || !structure" @click="compute">Compute Voronoi</button>
    </div>
    <dl v-if="summary" class="summary-grid" data-testid="voronoi-result" :data-result="JSON.stringify(summary)">
      <div><dt>Cells</dt><dd>{{ summary.cells }}</dd></div>
      <div><dt>Total volume</dt><dd>{{ summary.total.toFixed(4) }} Å³</dd></div>
      <div><dt>Mean volume</dt><dd>{{ summary.mean.toFixed(4) }} Å³</dd></div>
      <div><dt>Min / max</dt><dd>{{ summary.min.toFixed(3) }} / {{ summary.max.toFixed(3) }}</dd></div>
      <div><dt>First faces</dt><dd>{{ summary.faces }}</dd></div>
      <div><dt>Solid angle</dt><dd>{{ summary.solidAngle.toFixed(5) }} sr</dd></div>
    </dl>
    <p v-if="error" class="error">{{ error }}</p>
  </details>
</template>

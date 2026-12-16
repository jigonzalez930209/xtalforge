<script setup lang="ts">
import { computed, ref } from 'vue'

const props = defineProps<{ structure: any; busy: boolean }>()
const rMax = ref(6.0)
const binWidth = ref(0.1)
const smoothing = ref(1)
const data = ref<any | null>(null)
const error = ref('')

const summary = computed(() => {
  if (!data.value) return null
  const r: number[] = data.value.r ?? []
  const total: number[] = data.value.total ?? []
  const coord: number[] = data.value.coordination ?? []
  let peak = 0
  for (let index = 1; index < total.length - 1; index += 1) {
    if (total[index] > total[peak] && total[index] >= total[index - 1] && total[index] >= total[index + 1]) {
      peak = index
      break
    }
  }
  return {
    bins: total.length,
    density: Number(data.value.density),
    firstPeak: r[peak] ?? 0,
    coordination: coord[peak] ?? 0,
  }
})

function compute() {
  try {
    data.value = JSON.parse(
      props.structure.radialDistributionJson(
        Number(rMax.value),
        Number(binWidth.value),
        Number(smoothing.value),
      ),
    )
    error.value = ''
  } catch (caught: any) {
    error.value = caught?.code ? `${caught.code}: ${caught.message}` : String(caught?.message ?? caught)
    data.value = null
  }
}
</script>

<template>
  <details open>
    <summary>Radial distribution</summary>
    <div class="row">
      <label>r max (Å)<input v-model.number="rMax" type="number" min="1" step="0.5" /></label>
      <label>bin (Å)<input v-model.number="binWidth" type="number" min="0.01" step="0.01" /></label>
      <label>smoothing<input v-model.number="smoothing" type="number" min="0" /></label>
      <button :disabled="busy || !structure" @click="compute">Compute RDF</button>
    </div>
    <dl v-if="summary" class="summary-grid" data-testid="rdf-result" :data-result="JSON.stringify(summary)">
      <div><dt>Bins</dt><dd>{{ summary.bins }}</dd></div>
      <div><dt>Density</dt><dd>{{ summary.density.toFixed(4) }}</dd></div>
      <div><dt>First peak</dt><dd>{{ summary.firstPeak.toFixed(3) }} Å</dd></div>
      <div><dt>Coordination</dt><dd>{{ summary.coordination.toFixed(3) }}</dd></div>
    </dl>
    <p v-if="error" class="error">{{ error }}</p>
  </details>
</template>

<script setup lang="ts">
import { ref } from 'vue'

const props = defineProps<{ structure: any; busy: boolean }>()
const surfaces = ref(
  '[1,0,0,1],[-1,0,0,1],[0,1,0,1],[0,-1,0,1],[0,0,1,1],[0,0,-1,1]',
)
const shape = ref<any | null>(null)
const error = ref('')

function compute() {
  try {
    const entries = JSON.parse(`[${surfaces.value}]`)
    const directions = entries.map((item: number[]) => [
      Number(item[0]),
      Number(item[1]),
      Number(item[2]),
      Number(item[3]),
    ])
    shape.value = JSON.parse(props.structure.wulffJson(JSON.stringify({ surfaces: directions })))
    error.value = ''
  } catch (caught: any) {
    error.value = caught?.code ? `${caught.code}: ${caught.message}` : String(caught?.message ?? caught)
    shape.value = null
  }
}
</script>

<template>
  <details open>
    <summary>Wulff shape</summary>
    <div class="row">
      <label>surfaces (h,k,l,energy)<input v-model="surfaces" class="wide" /></label>
      <button :disabled="busy || !structure" @click="compute">Build Wulff shape</button>
    </div>
    <dl v-if="shape" class="summary-grid" data-testid="wulff-result" :data-result="JSON.stringify(shape)">
      <div><dt>Vertices</dt><dd>{{ shape.vertices?.length ?? 0 }}</dd></div>
      <div><dt>Facets</dt><dd>{{ shape.facets?.length ?? 0 }}</dd></div>
      <div><dt>Volume</dt><dd>{{ Number(shape.volume).toFixed(4) }}</dd></div>
      <div><dt>Surface area</dt><dd>{{ Number(shape.surface_area).toFixed(4) }}</dd></div>
    </dl>
    <p v-if="error" class="error">{{ error }}</p>
  </details>
</template>

<script setup>
import { onMounted, ref } from 'vue'
import PlaygroundRefinePanel from './PlaygroundRefinePanel.vue'

const wasm = ref(null)
const structure = ref(null)
const text = ref('')
const busy = ref(false)
const error = ref('')

onMounted(async () => {
  try {
    const module = await import('xtalforge-wasm')
    await module.default()
    wasm.value = module
    const base = import.meta.env.BASE_URL
    const response = await fetch(`${base}samples/TiO2.cif`)
    text.value = await response.text()
    structure.value = module.Structure.fromText(text.value, '')
  } catch (caught) {
    error.value = caught?.message ?? String(caught)
  }
})
</script>

<template>
  <div class="powder-demo">
    <p v-if="error" class="error">{{ error }}</p>
    <p v-else-if="!wasm" class="status">Loading the WebAssembly module…</p>
    <PlaygroundRefinePanel v-if="wasm && structure" :wasm="wasm" :structure="structure" :busy="busy" />
  </div>
</template>

<style scoped>
.powder-demo {
  border: 1px solid var(--vp-c-divider);
  border-radius: 8px;
  padding: 1rem;
}
.status {
  color: var(--vp-c-text-2);
  font-size: 0.9rem;
}
.error {
  color: var(--vp-c-danger-1);
}
</style>

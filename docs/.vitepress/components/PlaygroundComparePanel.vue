<script setup lang="ts">
import { ref } from 'vue'
import { SAMPLES } from '../playground/samples'

const props = defineProps<{ wasm: any; structure: any; busy: boolean }>()
const reference = ref('Si')
const result = ref<any | null>(null)
const error = ref('')
const fileText = ref('')
const fileName = ref('')

async function onFile(event: Event) {
  const file = (event.target as HTMLInputElement).files?.[0]
  if (!file) return
  fileText.value = await file.text()
  fileName.value = file.name
}

async function compare() {
  if (!props.structure) return
  try {
    let text = fileText.value
    if (!text) {
      const sample = SAMPLES.find((item) => item.id === reference.value) ?? SAMPLES[0]
      const base = import.meta.env.BASE_URL
      const response = await fetch(`${base}samples/${sample.file}`)
      text = await response.text()
    }
    const other = props.wasm.Structure.fromText(text, '')
    result.value = JSON.parse(props.structure.matchStructure(other, '{}'))
    error.value = ''
  } catch (caught: any) {
    error.value = caught?.code ? `${caught.code}: ${caught.message}` : String(caught?.message ?? caught)
    result.value = null
  }
}

</script>

<template>
  <details open>
    <summary>Compare structures</summary>
    <div class="row">
      <label>
        reference
        <select v-model="reference">
          <option v-for="sample in SAMPLES" :key="sample.id" :value="sample.id">{{ sample.label }}</option>
        </select>
      </label>
      <label>file<input type="file" accept=".cif,.poscar,.vasp,.xyz" @change="onFile" /></label>
      <button :disabled="busy || !structure" @click="compare">Match</button>
    </div>
    <p v-if="fileName" class="hint">{{ fileName }}</p>
    <p v-if="result" class="mono" data-testid="compare-result" :data-result="JSON.stringify(result)">
      matched {{ result.matched }} · RMS {{ Number(result.rms).toFixed(4) }} Å ·
      {{ result.n_atoms }} atoms
    </p>
    <p v-if="error" class="error">{{ error }}</p>
  </details>
</template>

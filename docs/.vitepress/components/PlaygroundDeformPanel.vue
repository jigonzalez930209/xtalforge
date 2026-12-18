<script setup lang="ts">
import { ref } from 'vue'

const props = defineProps<{ structure: any; busy: boolean }>()
const emit = defineEmits<{ (event: 'apply', handle: any, name: string): void }>()
const strain = ref(0.01)
const volume = ref(0)
const density = ref(0)
const result = ref<any | null>(null)
const error = ref('')

function apply() {
  try {
    const options: Record<string, number> = {}
    if (Number(volume.value) > 0) options.volume = Number(volume.value)
    if (Number(density.value) > 0) options.density = Number(density.value)
    if (!options.volume && !options.density) {
      options.voigt = [Number(strain.value), 0, 0, 0, 0, 0]
    }
    const handle = props.structure.deformStructure(JSON.stringify(options))
    result.value = handle.toSummary()
    error.value = ''
    emit('apply', handle, 'deformed')
  } catch (caught: any) {
    error.value = caught?.code ? `${caught.code}: ${caught.message}` : String(caught?.message ?? caught)
  }
}
</script>

<template>
  <details open>
    <summary>Deform structure</summary>
    <div class="row">
      <label>strain<input v-model.number="strain" type="number" step="0.005" /></label>
      <label>volume (Å³)<input v-model.number="volume" type="number" min="0" step="1" /></label>
      <label>density (g/cm³)<input v-model.number="density" type="number" min="0" step="0.1" /></label>
      <button :disabled="busy || !structure" @click="apply">Apply deformation</button>
    </div>
    <p v-if="result" class="mono" data-testid="deform-result" :data-result="JSON.stringify(result)">
      volume {{ Number(result.volume).toFixed(4) }} Å³ · density
      {{ Number(result.density).toFixed(4) }} g/cm³ · {{ result.n_atoms }} atoms
    </p>
    <p v-if="error" class="error">{{ error }}</p>
  </details>
</template>

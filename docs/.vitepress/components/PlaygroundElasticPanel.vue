<script setup lang="ts">
import { ref } from 'vue'

const props = defineProps<{ structure: any; busy: boolean }>()
const strain = ref(0.005)
const relaxIons = ref(false)
const result = ref<any | null>(null)
const error = ref('')

function compute() {
  try {
    result.value = JSON.parse(
      props.structure.elasticTensorJson(
        Number(strain.value),
        JSON.stringify({ relax_ions: Boolean(relaxIons.value), symmetry_reduce: true }),
      ),
    )
    error.value = ''
  } catch (caught: any) {
    error.value = caught?.code ? `${caught.code}: ${caught.message}` : String(caught?.message ?? caught)
    result.value = null
  }
}
</script>

<template>
  <details open>
    <summary>Elastic tensor</summary>
    <div class="row">
      <label>strain<input v-model.number="strain" type="number" step="0.001" /></label>
      <label class="check"><input v-model="relaxIons" type="checkbox" /> relax ions</label>
      <button :disabled="busy || !structure" @click="compute">Compute elastic tensor</button>
    </div>
    <dl v-if="result" class="summary-grid" data-testid="elastic-result" :data-result="JSON.stringify(result)">
      <div><dt>C11</dt><dd>{{ Number(result.stiffness?.[0]?.[0]).toFixed(3) }} GPa</dd></div>
      <div><dt>C12</dt><dd>{{ Number(result.stiffness?.[0]?.[1]).toFixed(3) }} GPa</dd></div>
      <div><dt>C44</dt><dd>{{ Number(result.stiffness?.[3]?.[3]).toFixed(3) }} GPa</dd></div>
      <div><dt>Bulk (Hill)</dt><dd>{{ Number(result.bulk_modulus_hill).toFixed(3) }} GPa</dd></div>
      <div><dt>Shear (Hill)</dt><dd>{{ Number(result.shear_modulus_hill).toFixed(3) }} GPa</dd></div>
      <div><dt>Poisson</dt><dd>{{ Number(result.poisson_ratio).toFixed(4) }}</dd></div>
      <div><dt>Stable</dt><dd>{{ result.stable }}</dd></div>
    </dl>
    <p v-if="error" class="error">{{ error }}</p>
  </details>
</template>

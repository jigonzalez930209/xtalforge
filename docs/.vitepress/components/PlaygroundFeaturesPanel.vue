<script setup lang="ts">
import PlaygroundComparePanel from './PlaygroundComparePanel.vue'
import PlaygroundDeformPanel from './PlaygroundDeformPanel.vue'
import PlaygroundVoronoiPanel from './PlaygroundVoronoiPanel.vue'
import PlaygroundWulffPanel from './PlaygroundWulffPanel.vue'
import PlaygroundRdfPanel from './PlaygroundRdfPanel.vue'
import PlaygroundElasticPanel from './PlaygroundElasticPanel.vue'

defineProps<{ wasm: any; structure: any; busy: boolean }>()
const emit = defineEmits<{ (event: 'apply', handle: any, name: string): void }>()
</script>

<template>
  <section class="tab-section features">
    <PlaygroundComparePanel :wasm="wasm" :structure="structure" :busy="busy" />
    <PlaygroundDeformPanel :structure="structure" :busy="busy" @apply="(handle, name) => emit('apply', handle, name)" />
    <PlaygroundVoronoiPanel :structure="structure" :busy="busy" />
    <PlaygroundWulffPanel :structure="structure" :busy="busy" />
    <PlaygroundRdfPanel :structure="structure" :busy="busy" />
    <PlaygroundElasticPanel :structure="structure" :busy="busy" />
  </section>
</template>

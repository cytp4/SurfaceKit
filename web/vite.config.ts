import { defineConfig } from 'vite';
export default defineConfig({base:'/',build:{outDir:'../surface_workflow/web/static',emptyOutDir:true,
  rollupOptions:{onwarn(warning,warn){if(warning.code!=='MODULE_LEVEL_DIRECTIVE')warn(warning);},
  output:{manualChunks:{ui:['antd','@ant-design/icons'],react:['react','react-dom']}}}}});

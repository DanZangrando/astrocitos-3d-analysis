import { PHASE_DEVELOPMENT_SERVER } from "next/constants.js";

// `npm run build` exporta archivos estáticos (web/out) que sirve FastAPI: quien usa la app no necesita Node.
// `npm run dev` reenvía /api a la API de ./run_app.sh (127.0.0.1:8766). `output: "export"` y `rewrites` no conviven.
export default (fase) => {
  const dev = fase === PHASE_DEVELOPMENT_SERVER;
  return {
    trailingSlash: true,
    devIndicators: false,
    agentRules: false,
    images: { unoptimized: true },
    ...(dev
      ? { skipTrailingSlashRedirect: true, rewrites: async () => [{ source: "/api/:ruta*", destination: "http://127.0.0.1:8766/api/:ruta*" }] }
      : { output: "export" }),
  };
};

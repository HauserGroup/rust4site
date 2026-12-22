// Runs the calculation off the page's thread. The page cancels by terminating this worker.
import init, { analyze, inspect_alignment, inspect_structure, map, select } from "./pkg/rust4site_wasm.js";

const ready = init();
const tasks = {
  alignment: inspect_alignment,
  map,
  select,
  structure: inspect_structure,
  analyze: (request) => analyze(request, (stage, share) => postMessage({ stage, share })),
};

onmessage = async ({ data: { id, task, text } }) => {
  try {
    await ready;
    postMessage({ id, result: JSON.parse(tasks[task](text)) });
  } catch (error) {
    // Expected failures arrive as JSON text. Anything else is a fault in the program or its loading.
    const failure = typeof error === "string" ? JSON.parse(error) : { input: "run", message: `The calculation could not run (${error}). Reload the page and try again.` };
    postMessage({ id, failure });
  }
};

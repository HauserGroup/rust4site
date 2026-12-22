// Runs before the page is drawn, so a saved choice of light or dark does not flash the other one.
try {
  const saved = localStorage.getItem("theme");
  if (saved === "light" || saved === "dark") document.documentElement.dataset.theme = saved;
} catch {
  // Storage is blocked. The page follows the system.
}

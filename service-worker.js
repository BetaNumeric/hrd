const appRoot = new URL(self.registration.scope);
const cachePrefix = `hr-diagram:${appRoot.href}:`;
const cacheName = `${cachePrefix}v3`;
const appShell = new URL("index.html", appRoot);
const assets = ["manifest.json", "icons/icon_32.png", "icons/icon_192.png", "icons/icon_512.png"]
  .map((path) => new URL(path, appRoot));
const cacheKeys = new Map(assets.map((url) => [url.pathname, url.href]));
cacheKeys.set(appRoot.pathname, appShell.href);
cacheKeys.set(appShell.pathname, appShell.href);

self.addEventListener("install", (event) => {
  // The single HTML file already contains the catalogs, fonts, and renderer.
  // Store one copy for both the launch URL and direct index.html visits.
  const requests = [appShell, ...assets].map((url) => new Request(url, { cache: "reload" }));
  event.waitUntil((async () => {
    const cache = await caches.open(cacheName);
    await cache.addAll(requests);
    await self.skipWaiting();
  })());
});

self.addEventListener("activate", (event) => {
  event.waitUntil((async () => {
    const names = await caches.keys();
    await Promise.all(names.filter((name) => name.startsWith(cachePrefix) && name !== cacheName)
      .map((name) => caches.delete(name)));
    await self.clients.claim();
  })());
});

self.addEventListener("fetch", (event) => {
  const { request } = event;
  if (request.method !== "GET") return;
  const url = new URL(request.url);
  if (url.origin !== appRoot.origin) return;
  const relativePath = url.pathname.slice(appRoot.pathname.length);
  if (url.pathname.startsWith(appRoot.pathname) && /^assets\/gaia-survey\/tile-[0-7]+\.bin$/.test(relativePath)
      && /^[a-f0-9]{16}$/.test(url.searchParams.get("v") || "")) {
    // Tiles are versioned by their data. Cache regions as they are visited.
    event.respondWith((async () => {
      const cache = await caches.open(cacheName);
      const cached = await cache.match(request);
      if (cached) return cached;
      const response = await fetch(request);
      if (response.ok) await cache.put(request, response.clone()).catch(() => {});
      return response;
    })());
    return;
  }
  const key = cacheKeys.get(url.pathname);
  if (!key) return;

  // Revalidate online so ordinary HTML and catalog updates arrive on reload.
  // Deliver the response while the cache write finishes in the background.
  const network = fetch(request, { cache: "no-cache" }).catch(() => null);
  event.waitUntil(network.then(async (response) => {
    if (!response?.ok) return;
    const copy = response.clone();
    const cache = await caches.open(cacheName);
    await cache.put(key, copy);
  }).catch(() => {}));
  event.respondWith(network.then(async (response) => {
    if (response?.ok) return response;
    const cached = await caches.match(key, { cacheName }).catch(() => null);
    return cached ?? response ?? Response.error();
  }));
});

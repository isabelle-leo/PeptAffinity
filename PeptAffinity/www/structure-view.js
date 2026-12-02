// Keep the displayed NGL model and its downloadable correlation plot in sync.
window.PeptAffinityStructure = (() => {
  let view = null;
  let exporting = false;
  let revision = 0;
  let coordinateRequest = null;
  const button = () => document.getElementById("structure_snapshot");

  function matchesSelection(model) {
    return document.getElementById("selected_result")?.value === model.gene &&
      document.getElementById("selected_isoforms")?.value === model.isoform;
  }

  function setModelStatus(message) {
    document.getElementById("structure-model-status").textContent = message;
    document.getElementById("structure-card").classList.toggle("model-unavailable", Boolean(message));
  }

  async function validateModel(text, format, accession, sequence, database) {
    const marker = "REMARK 900 PEPTAFFINITY ALPHAFOLD 3 MODEL ";
    const header = text.split("\n", 1)[0].trimEnd();
    const markedPdb = format === "pdb" && header.startsWith(marker);
    if (markedPdb && header !== marker + accession) {
      throw new Error("the PDB names a different isoform");
    }
    const parsed = await NGL.autoLoad(new Blob([text]), { ext: format });
    try {
      const cif = parsed.extraData.cif;
      // The McCleary 3.0.1 writer puts its release in the ModelCIF model group.
      const group = String(cif?.ma_model_list?.model_group_name || "");
      const software = String(cif?.software?.name || "");
      if (!database && format === "cif" && !/AlphaFold[- ]?3\b/i.test(software) &&
          !(/AlphaFold/i.test(software) && /AlphaFold[^()]*\(3\.\d/i.test(group))) {
        throw new Error("the file does not identify an AlphaFold 3 prediction");
      }
      if (parsed.modelStore.count !== 1 || parsed.chainStore.count !== 1 ||
          parsed.residueStore.count !== sequence.length) {
        throw new Error("the chain or sequence length differs from the selected isoform");
      }
      parsed.eachResidue(residue => {
        const letter = residue.resname === "SEC" ? "U" : residue.getResname1();
        const ca = residue.getAtomIndexByName("CA");
        if (residue.resno !== residue.index + 1 || residue.inscode || letter !== sequence[residue.index] ||
            ca === undefined || ca < 0) {
          throw new Error("the coordinates or residue numbering differ from the app FASTA");
        }
      });
      if (database) return "afdb";
      return markedPdb || format === "cif" ? "af3" : "pdb";
    } finally {
      parsed.dispose();
    }
  }

  function readCoordinates(files, databaseUrl, accession, sequence) {
    const key = JSON.stringify([files, databaseUrl, accession, sequence]);
    if (coordinateRequest?.key === key) return coordinateRequest.promise;
    coordinateRequest?.controller.abort();
    const controller = new AbortController();
    const request = { key, controller };
    coordinateRequest = request;
    request.promise = (async () => {
      let problem;
      const sources = databaseUrl ? [...files, { url: databaseUrl, database: true }] : files;
      for (const file of sources) {
        try {
          const response = await fetch(file.url, { mode: "same-origin", signal: controller.signal });
          if (response.status === 404) continue;
          if (!response.ok) throw new Error(file.database ? "AlphaFold DB is unavailable" : "HTTP " + response.status);
          const format = file.format || (response.headers.get("content-type")?.includes("mmcif") ? "cif" : "pdb");
          const contents = await response.text();
          const source = await validateModel(contents, format, accession, sequence, file.database);
          return { contents, format, source };
        } catch (error) {
          if (controller.signal.aborted) throw error;
          problem = error;
        }
      }
      throw new Error(problem ? "Could not display the structure for " + accession + " (" + problem.message + ")." :
        "No matching structure is available for " + accession + " locally or in AlphaFold DB.");
    })().catch(error => {
      if (coordinateRequest === request) coordinateRequest = null;
      throw error;
    });
    return request.promise;
  }

  async function loadSelection(event, current) {
    const { x } = event.value;
    const structure = x.structures[0];
    const active = () => revision === current && matchesSelection(x.snapshot);
    if (!active()) return;
    setModelStatus("Loading structure…");
    const file = await readCoordinates(x.modelFiles, x.databaseUrl, x.snapshot.isoform, x.sequence);
    if (!active()) return;
    setModelStatus("");
    // Let the installed NGLVieweR binding render the selected file with the original styles and hooks.
    const loaded = { ...structure, type: "file", data: file.contents, file_ext: file.format };
    const snapshot = { ...x.snapshot, source: file.source };
    await event.binding.onValueChange({ ...event.value, x: { ...x, snapshot, structures: [loaded] } });
  }

  function layersReady(stage) {
    const layers = stage.compList[0]?.reprList;
    return stage.compList.length === 1 && layers?.length === 2 && layers.every(layer =>
      layer.repr.tasks.count === 0 && layer.repr.bufferList.length > 0
    );
  }

  function canExport() {
    return view && layersReady(view.stage) &&
      view.stage.compList[0].reprList[0].repr.colorScheme === view.ribbon.color &&
      matchesSelection(view.model) &&
      !document.querySelector("#alphafold_warn .alert");
  }

  function updateButton() {
    const ready = canExport();
    button().disabled = exporting || !ready;
    if (ready) view.stage.viewer.signals.rendered.remove(updateButton);
  }

  function invalidate() {
    if (view) view.stage.viewer.signals.rendered.remove(updateButton);
    view = null;
    button().disabled = true;
  }

  function trackComponent(component) {
    // NGLVieweR registers a color scheme for each of the ribbon and the surface.
    component.signals.representationAdded.add(layer => {
      const scheme = layer.repr.colorScheme;
      component.signals.disposed.addOnce(() => NGL.ColormakerRegistry.removeScheme(scheme));
    });
    component.signals.representationAdded.addOnce(layer => {
      const stage = component.stage;
      const scheme = layer.repr.colorScheme;
      if (!view || view.stage !== stage || view.ribbon.color === scheme) return;

      // A superseded file load can finish after NGLVieweR has switched models.
      // Let the widget finish adding its layers before disposing of that component.
      const current = view;
      const hasCurrent = stage.compList.some(c => c.reprList?.[0]?.repr.colorScheme === current.ribbon.color);
      const camera = hasCurrent && stage.viewerControls.getOrientation();
      queueMicrotask(async () => {
        if (!stage.compList.includes(component)) return;
        component.setVisibility(false);
        if (camera && view === current) stage.viewerControls.orient(camera);
        // NGL surface workers can still be reading the component's atoms.
        await Promise.all(component.reprList.map(({ repr }) =>
          new Promise(done => repr.tasks.onZeroOnce(done))
        ));
        stage.removeComponent(component);
        updateButton();
      });
    });
  }

  function bind(stage, model, ribbon) {
    invalidate();
    view = { stage, model, ribbon };
    stage.signals.componentAdded.add(trackComponent);
    stage.viewer.signals.rendered.add(updateButton);
    updateButton();
  }

  async function drawFigure(blob, model) {
    const image = new Image();
    const url = URL.createObjectURL(blob);
    try {
      image.src = url;
      await image.decode();
      const canvas = document.createElement("canvas");
      canvas.width = Math.max(image.width, 560);
      const credited = model.source === "af3" || model.source === "afdb";
      canvas.height = image.height + (credited ? 270 : 210);
      const ctx = canvas.getContext("2d");
      const center = canvas.width / 2;
      ctx.fillStyle = "white";
      ctx.fillRect(0, 0, canvas.width, canvas.height);
      ctx.fillStyle = "#171717";
      ctx.textAlign = "center";
      ctx.font = "bold 30px Helvetica, Arial, sans-serif";
      ctx.fillText(model.gene + " · " + model.isoform, center, 42, canvas.width - 48);
      ctx.drawImage(image, center - image.width / 2, 60);

      const top = image.height + 108;
      const width = Math.min(canvas.width - 112, 520);
      const left = center - width / 2;
      const gradient = ctx.createLinearGradient(left, 0, left + width, 0);
      model.palette.forEach((color, i) => gradient.addColorStop(i / (model.palette.length - 1), color));
      ctx.font = "22px Helvetica, Arial, sans-serif";
      ctx.fillText("Median MS–Olink correlation", center, top - 12);
      ctx.fillStyle = gradient;
      ctx.fillRect(left, top, width, 14);
      ctx.fillStyle = "#171717";
      ctx.font = "18px Helvetica, Arial, sans-serif";
      [-1, -0.5, 0, 0.5, 1].forEach((tick, i) => {
        ctx.fillText(String(tick), left + width * i / 4, top + 39);
      });
      const label = "No mapped correlation";
      const keyLeft = center - (ctx.measureText(label).width + 24) / 2;
      ctx.fillStyle = "#E6E8EB";
      ctx.fillRect(keyLeft, top + 61, 16, 16);
      ctx.fillStyle = "#4a4a4a";
      ctx.textAlign = "left";
      ctx.fillText(label, keyLeft + 24, top + 75);
      if (credited) {
        ctx.textAlign = "center";
        ctx.font = "16px Helvetica, Arial, sans-serif";
        const credit = model.source === "af3" ? "AlphaFold 3 · Abramson et al., Nature (2024) · doi:10.1038/s41586-024-07487-w" :
          "AlphaFold Protein Structure Database · CC BY 4.0";
        const resource = model.source === "af3" ? "AF3 output terms: github.com/google-deepmind/alphafold3/blob/main/OUTPUT_TERMS_OF_USE.md" :
          "alphafold.ebi.ac.uk/entry/" + model.isoform;
        ctx.fillText(credit, center, top + 112, canvas.width - 32);
        ctx.fillText(resource, center, top + 136, canvas.width - 32);
      }
      return await new Promise((resolve, reject) => {
        canvas.toBlob(png => png ? resolve(png) : reject(new Error("PNG encoding failed")), "image/png");
      });
    } finally {
      URL.revokeObjectURL(url);
    }
  }

  async function download() {
    if (exporting || !canExport()) return;
    const captured = view;
    const { stage, model } = captured;
    const spinning = !stage.spinAnimation.paused;
    const spinSwitch = document.getElementById("spin_switch");
    const spinWasChecked = spinSwitch.checked;
    exporting = true;
    updateButton();
    try {
      if (spinning) stage.setSpin(false);
      // The visible layers are ready even if a discarded model still has pending stage tasks.
      const image = await stage.viewer.makeImage({ factor: 2, antialias: true, transparent: false });
      const png = await drawFigure(image, model);
      if (view === captured && canExport()) {
        const filename = ("PeptAffinity_" + model.gene + "_" + model.isoform).replace(/[^A-Za-z0-9._-]/g, "_");
        NGL.download(png, filename + ".png");
        Shiny.setInputValue("alphafold_png_saved", 1, { priority: "event" });
      }
    } catch (error) {
      Shiny.notifications.show({ html: "The structure PNG could not be saved. Please try again.", type: "error" });
    } finally {
      if (view === captured && spinning && spinSwitch.checked === spinWasChecked) stage.setSpin(true);
      exporting = false;
      updateButton();
    }
  }

  $(document).on("shiny:recalculating shiny:error", "#NGL_plot", () => { revision++; invalidate(); });
  $(document).on("shiny:value", "#NGL_plot", event => {
    if (!event.binding || !event.value?.x?.snapshot) return;
    event.preventDefault();
    const current = ++revision;
    invalidate();
    loadSelection(event, current).catch(error => {
      if (revision === current && matchesSelection(event.value.x.snapshot)) {
        setModelStatus(error.message);
      }
    });
  });
  $(document).on("click", "#structure_snapshot", download);
  return { bind, layersReady };
})();

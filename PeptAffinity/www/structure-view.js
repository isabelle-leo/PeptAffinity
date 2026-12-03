function forgetPickerSuggestions(control) {
  const selected = new Set(control.items);
  for (const key of Object.keys(control.options)) {
    if (!selected.has(key)) control.removeOption(key, true);
  }
  control.loadedSearches = {};
  control.lastQuery = null;
}

// A pinned close button for the two searchable multi-select menus.
Selectize.define("picker_collapse", function() {
  this.on("initialize", () => {
    const button = document.createElement("button");
    const label = this.$input[0].closest(".feature-picker").querySelector("label").textContent.trim();
    button.type = "button";
    button.className = "picker-collapse";
    button.tabIndex = -1;
    button.dataset.selectable = "";
    button.setAttribute("aria-label", "Close " + label + " menu");
    button.title = "Close menu";
    this.$dropdown[0].prepend(button);

    // Selectize sends pointer and keyboard activation through the same handler.
    const selectOption = this.onOptionSelect;
    this.onOptionSelect = function(event) {
      if ($(event.currentTarget)[0] !== button) return selectOption.call(this, event);
      event.preventDefault?.();
      event.stopPropagation?.();
      if (event.type === "mouseup") return; // The same gesture also dispatches click.
      this.$input.trigger("picker:collapse");
      this.close();
      this.blur();
    };
  });
});

Selectize.define("sequence_feature_menu", function() {
  const control = this;
  const field = this.$input[0].closest(".sequence-feature-field");
  const bar = field.querySelector(".picker-groups");
  const status = document.createElement("div");
  status.className = "picker-no-options";
  status.setAttribute("role", "status");
  let group = field.dataset.group;
  let request;
  let shownQuery = null;
  const groupRequests = new Map();

  function optionsUrl(value) {
    const url = new URL(field.dataset.optionsUrl, document.baseURI);
    url.searchParams.set("context", field.dataset.context);
    url.searchParams.set("group", value === "all_features" ? "" : value);
    return url;
  }

  function markGroup() {
    if (!bar) return;
    for (const button of bar.querySelectorAll("button[data-group]")) {
      const active = button.dataset.group === group;
      if (button.dataset.group === "all_features") {
        button.disabled = active && !control.getTextboxValue();
        button.toggleAttribute("data-selectable", !button.disabled);
      } else button.setAttribute("aria-pressed", String(active));
      if (active) control.settings.placeholder = (group === "all_features" ? "All features" : button.textContent) + " · type a name or range…";
    }
    control.updatePlaceholder();
  }

  function updateGroupToggles() {
    if (!bar) return;
    const counts = new Map();
    for (const id of control.items) {
      const value = control.options[id].group;
      counts.set(value, (counts.get(value) || 0) + 1);
    }
    for (const button of bar.querySelectorAll("[data-toggle-group]")) {
      const value = button.dataset.toggleGroup;
      const complete = counts.get(value) === Number(button.dataset.count);
      const busy = groupRequests.has(value);
      button.setAttribute("aria-pressed", String(complete));
      button.setAttribute("aria-busy", String(busy));
      button.setAttribute("aria-disabled", String(busy));
      button.title = (complete ? "Remove all features in " : "Add all features in ") + button.dataset.label;
      button.setAttribute("aria-label", button.title);
    }
  }

  function applyGroup(values, action) {
    const query = control.getTextboxValue();
    const keepOpen = control.isOpen;
    control.applyingFeatureGroup = true;
    try {
      control.setValue(values); // One Shiny change and one plot update for the whole group.
    } finally {
      control.applyingFeatureGroup = false;
    }
    if (keepOpen) {
      control.open();
      control.setTextboxValue(query);
      control.onSearchChange(query);
      control.positionDropdown();
    }
    Shiny.setInputValue("sequence_filter_action", action, {priority:"event"});
  }

  async function toggleGroup(button) {
    const value = button.dataset.toggleGroup;
    if (groupRequests.has(value)) return;
    if (button.getAttribute("aria-pressed") === "true") {
      applyGroup(control.items.filter(id => control.options[id].group !== value), "feature_group_remove");
      return;
    }
    const pending = new AbortController();
    groupRequests.set(value, pending);
    updateGroupToggles();
    const url = optionsUrl(value);
    url.searchParams.set("all", "group");
    try {
      const response = await fetch(url, {signal: pending.signal, mode: "same-origin"});
      if (!response.ok) throw new Error("Feature group unavailable");
      const choices = await response.json();
      if (pending.signal.aborted || !field.isConnected || field.closest("#sequence-annotations").getAttribute("aria-busy") === "true") return;
      control.addOption(choices);
      const values = new Set(control.items);
      for (const choice of choices) values.add(choice.value);
      applyGroup([...values], "feature_group_add");
    } catch (_) {
      if (!pending.signal.aborted && field.isConnected) status.textContent = "Couldn’t add this group. Tap + to try again.";
    } finally {
      if (groupRequests.get(value) === pending) groupRequests.delete(value);
      if (field.isConnected) updateGroupToggles();
    }
  }

  function cancelGroupRequests() {
    for (const pending of groupRequests.values()) pending.abort();
    groupRequests.clear();
    updateGroupToggles();
  }

  function searchAgain() {
    request?.abort();
    shownQuery = null;
    forgetPickerSuggestions(control);
    control.$dropdown_content.attr("aria-busy", "true");
    status.textContent = "";
    control.onSearchChange(control.getTextboxValue());
  }

  control.settings.setFirstOptionActive = true; // Keep the group buttons available for an empty search.
  control.settings.load = async function(query, done) {
    request?.abort();
    const current = new AbortController();
    request = current;
    const url = optionsUrl(group);
    url.searchParams.set("q", query);
    control.$dropdown_content.attr("aria-busy", "true");
    let options;
    try {
      const response = await fetch(url, {signal: current.signal, mode: "same-origin"});
      if (response.ok) options = await response.json();
    } catch (_) { /* A newer search can cancel this one. */ }
    if (current.signal.aborted || !field.isConnected || query !== control.getTextboxValue()) return done([]);
    const selected = new Set(control.items);
    if (options) options = options.filter(option => !selected.has(option.value));
    forgetPickerSuggestions(control);
    shownQuery = options ? query : null;
    if (options) control.loadedSearches[query] = true;
    control.$dropdown_content.removeAttr("aria-busy");
    status.textContent = !options ? "Reopen the menu to retry." : options.length ? "" :
      query ? "No matching features." : "No more features to add.";
    done((options || []).map(option => ({...option, search: query})));
    if (!options?.length) control.refreshOptions(false);
  };

  control.on("initialize", () => {
    control.$dropdown_content[0].after(status);
    if (bar) {
      control.$dropdown_content[0].before(bar);
      bar.hidden = false;
      field.querySelector(".picker-clear").addEventListener("click", cancelGroupRequests);
      updateGroupToggles();
    }
    markGroup();
    // An empty result list still has a close button and may have feature groups.
    const keyDown = control.onKeyDown;
    control.onKeyDown = function(event) {
      if (this.isOpen && !this.$activeOption?.length && ["ArrowUp", "ArrowDown"].includes(event.key)) {
        this.setActiveOption(this.$dropdown.find(".picker-collapse"));
        event.preventDefault();
        return;
      }
      return keyDown.call(this, event);
    };
    const selectOption = control.onOptionSelect;
    control.onOptionSelect = function(event) {
      const button = $(event.currentTarget)[0];
      const results = control.$dropdown_content[0];
      if (!bar?.contains(button)) {
        if (results.contains(button) && results.getAttribute("aria-busy") === "true") return;
        return selectOption.call(this, event);
      }
      event.preventDefault?.();
      event.stopPropagation?.();
      if (event.type === "mouseup" || button.disabled) return;
      if (button.dataset.toggleGroup) return toggleGroup(button);
      group = button.dataset.group === group ? "all_features" : button.dataset.group;
      this.setTextboxValue("");
      markGroup();
      const isoform = field.closest("[data-sequence-isoform]").dataset.sequenceIsoform;
      Shiny.setInputValue("uniprot_group", {isoform, value: group});
      Shiny.setInputValue("sequence_filter_action", group, {priority:"event"});
      searchAgain();
    };
  });
  control.on("focus", () => control.onSearchChange(control.getTextboxValue()));
  control.on("change", () => { updateGroupToggles(); searchAgain(); });
  control.on("type", query => {
    if (query !== shownQuery) {
      delete control.loadedSearches[query];
      control.$dropdown_content.attr("aria-busy", "true");
    } else control.$dropdown_content.removeAttr("aria-busy");
    status.textContent = "";
    markGroup();
  });
  control.on("destroy", () => { request?.abort(); cancelGroupRequests(); });
});

// Keep the displayed NGL model and its downloadable correlation plot in sync.
window.PeptAffinityStructure = (() => {
  let view = null;
  let exporting = false;
  let revision = 0;
  let selectionVersion = 0;
  let coordinateRequest = null;
  let releaseCredit = null;
  let availableSources = { auto: "Automatic" };
  let detailChoices = {};
  const button = () => document.getElementById("structure_snapshot");
  const compactDisplay = () => matchMedia("(pointer: coarse), (max-width: 767px)").matches;

  function countInteraction(control, action) {
    if (action) Shiny.setInputValue("structure_plot_action", {
      control, action, source: document.getElementById("structure_source").value
    }, { priority: "event" });
  }

  const tracked = { structure_source: "source", spin_switch: "spin",
    experimental_pdb: "pdb_entry", hpa_partner: "hpa_partner", pdb_molecules: "also_present" };
  let gesture = null;
  // Selectize emits the same change event for server updates and for user input.
  function rememberGesture(event) {
    if (!event.isTrusted || !event.target.closest?.(".structure-controls")) return;
    const field = event.target.closest(".pretty, .shiny-input-container, .pdb-molecule-field");
    const input = field?.querySelector("select[id], input[type=checkbox][id]");
    if (!tracked[input?.id]) return;
    const current = { input, count: input.selectize?.items.length, clear: Boolean(event.target.closest("#pdb-molecules-clear")) };
    gesture = current;
    setTimeout(() => { if (gesture === current) gesture = null; }, 0);
  }
  for (const type of ["keydown", "mouseup", "click"]) document.addEventListener(type, rememberGesture, true);
  $(document).on("picker:collapse", "#pdb_molecules", function() {
    if (gesture?.input === this) {
      countInteraction("also_present", "collapse");
      gesture = null;
    }
  });
  $(document).on("change", ".structure-controls select, .structure-controls input[type=checkbox]", function() {
    if (gesture?.input !== this) return;
    const {count, clear} = gesture;
    gesture = null;
    let action = "select";
    if (this.type === "checkbox") action = this.checked ? "on" : "off";
    if (this.id === "pdb_molecules") action = clear ? "clear" : this.selectize.items.length > count ? "add" : "remove";
    countInteraction(tracked[this.id], action);
  });

  function matchesSelection(model) {
    if ((model.selectionVersion ?? 0) !== selectionVersion) return false;
    const detail = model.mode === "hpa" ? document.getElementById("hpa_partner") :
      model.mode === "experimental" ? document.getElementById("experimental_pdb") : null;
    const selected = model.mode === "hpa" ? model.hpaModel : model.pdb;
    const context = detail?.closest("[data-structure-isoform]")?.dataset;
    if (model.chooseDetail && context?.structureIsoform === model.isoform &&
        (detail.dataset.noMatches === "true" || (detail.value && detail.value !== selected))) return false;
    return document.getElementById("selected_result")?.value === model.gene &&
      document.getElementById("selected_isoforms")?.value === model.isoform &&
      document.getElementById("structure_source")?.value === model.mode;
  }

  function setModelStatus(message, loading = false) {
    const text = document.getElementById("structure-status-text");
    if (text.textContent !== message) text.textContent = message;
    const card = document.getElementById("structure-card");
    card.classList.toggle("model-loading", loading);
    card.classList.toggle("model-unavailable", Boolean(message) && !loading);
    document.getElementById("ngl-container").setAttribute("aria-busy", String(loading));
  }

  const detailOutput = document.getElementById("structure_detail_ui");
  function updateDetailLayout() {
    const menu = document.getElementById("structure_source");
    const panel = document.getElementById("structure-details");
    const fields = detailOutput.firstElementChild;
    const ready = !menu.disabled && fields?.dataset.structureSource === menu.value &&
      fields.dataset.structureIsoform === menu.dataset.isoform;
    panel.dataset.source = menu.value;
    panel.hidden = ready ? !fields.childElementCount : !detailChoices[menu.value];
    panel.setAttribute("aria-busy", String(!ready && !panel.hidden));
  }
  new MutationObserver(updateDetailLayout).observe(detailOutput, { childList: true });

  function setSourceOptions(menu, choices, selected, busy) {
    const control = menu.selectize;
    if (control) {
      if (busy) control.disable();
      Object.entries(choices).forEach(([value, label], index) => {
        const option = { value, label, $order: index + 1 };
        if (control.options[value]) control.updateOption(value, option);
        else control.addOption(option);
      });
      control.setValue(selected, true);
      for (const value of Object.keys(control.options)) {
        if (!Object.hasOwn(choices, value)) control.removeOption(value, true);
      }
      control.refreshOptions(false);
      if (!busy) control.enable();
      control.$control_input.attr("aria-busy", String(busy));
    } else {
      // Shiny can announce the initial isoform before it binds the select input.
      menu.replaceChildren(...Object.entries(choices).map(([value, label]) =>
        new Option(label, value, value === selected, value === selected)));
      menu.disabled = busy;
    }
    menu.setAttribute("aria-busy", String(busy));
  }

  function checkSources(isoform) {
    const menu = document.getElementById("structure_source");
    if (!menu || (menu.disabled && menu.dataset.isoform === isoform)) return;
    const previous = menu.value || "auto";
    if (menu.dataset.isoform !== isoform) cancelCoordinates();
    menu.dataset.isoform = isoform;
    setSourceOptions(menu, { [previous]: availableSources[previous] || "Automatic" }, previous, true);
    updateDetailLayout();
    revision++;
    invalidate();
    setModelStatus("Checking available structures…", true);
  }

  Shiny.addCustomMessageHandler("structureSources", ({isoform, choices, details}) => {
    if (document.getElementById("selected_isoforms")?.value !== isoform) return;
    if (!choices) return checkSources(isoform);
    const menu = document.getElementById("structure_source");
    const previous = menu.value;
    const selected = Object.hasOwn(choices, previous) ? previous : "auto";
    availableSources = choices;
    detailChoices = details || {};
    menu.dataset.isoform = isoform;
    setSourceOptions(menu, choices, selected, false);
    updateDetailLayout();
    if (selected !== previous) $(menu).trigger("change");
    else if (!view && document.getElementById("structure-card").classList.contains("model-loading"))
      setModelStatus("Loading structure…", true);
  });

  function markMoleculeType(control, bar) {
    for (const button of bar.querySelectorAll("button")) {
      if (button.dataset.group) {
        button.setAttribute("aria-pressed", String(button.dataset.group === control.moleculeGroup));
      } else {
        button.disabled = !control.moleculeGroup && !control.getTextboxValue().trim();
        button.toggleAttribute("data-selectable", !button.disabled);
      }
    }
  }

  function moleculeTypeShortcuts(control, groups) {
    let bar = control.$dropdown[0].querySelector(".pdb-molecule-types");
    if (!bar) {
      bar = document.createElement("div");
      bar.className = "picker-groups pdb-molecule-types";
      bar.setAttribute("role", "group");
      bar.setAttribute("aria-label", "Browse by molecule type");
      control.$dropdown_content[0].before(bar);
      // Selectize sends mouse, touch and keyboard selections through this handler.
      const selectMolecule = control.onOptionSelect;
      control.onOptionSelect = function(event) {
        const button = $(event.currentTarget)[0];
        const results = this.$dropdown_content[0];
        if (!bar.contains(button)) {
          if (results.contains(button) && results.getAttribute("aria-busy") === "true") return;
          return selectMolecule.call(this, event);
        }
        event.preventDefault?.();
        event.stopPropagation?.();
        // Selectize dispatches both mouseup and click for one pointer gesture.
        if (event.type === "mouseup" || button.disabled) return;
        const next = button.dataset.group === this.moleculeGroup ? "" : button.dataset.group || "";
        if (gesture?.input === this.$input[0]) {
          const types = { Proteins: "proteins", "Nucleic acids": "nucleic_acids", "Glycan components": "glycans", "Other molecules": "other_molecules" };
          countInteraction("browse_type", next ? types[next] : "show_all");
          gesture = null;
        }
        this.moleculeGroup = next;
        this.setTextboxValue("");
        this.moleculeRequest?.abort();
        this.loadedSearches = {};
        markMoleculeType(this, bar);
        results.setAttribute("aria-busy", "true");
        this.onSearchChange("");
      };
    }
    if (groups.length < 2 && !control.moleculeGroup) {
      bar.replaceChildren();
      delete bar.dataset.groups;
      return;
    }
    const key = groups.join("|");
    if (bar.dataset.groups !== key) {
      const heading = document.createElement("div");
      heading.className = "picker-group-heading";
      heading.append("Molecule type");
      const reset = document.createElement("button");
      reset.type = "button";
      reset.tabIndex = -1;
      reset.textContent = "Show all";
      heading.append(reset);
      bar.replaceChildren(heading, ...groups.map(group => {
        const button = document.createElement("button");
        button.type = "button";
        button.tabIndex = -1;
        button.dataset.group = group;
        button.dataset.selectable = "";
        button.textContent = control.optgroups[group].browse;
        button.setAttribute("aria-label", "Browse " + button.textContent.toLowerCase());
        return button;
      }));
      bar.dataset.groups = key;
    }
    markMoleculeType(control, bar);
  }

  async function loadMolecules(control, query, done) {
    const field = control.$input[0].closest(".pdb-molecule-field");
    if (!field || query !== control.getTextboxValue()) return done([]);
    const request = new AbortController();
    control.moleculeRequest?.abort();
    control.moleculeRequest = request;
    const group = control.moleculeGroup || "";
    const url = new URL(field.dataset.optionsUrl, document.baseURI);
    url.searchParams.set("q", query);
    if (group) url.searchParams.set("type", group);
    url.searchParams.set("selected", JSON.stringify(control.items));
    let options = [];
    let groups = [];
    let responseOK = false;
    try {
      const response = await fetch(url, { signal: request.signal, mode: "same-origin" });
      if (response.ok) { ({options, groups} = await response.json()); responseOK = true; }
    } catch (_) { /* A newer search or selection can supersede this one. */ }
    if (request.signal.aborted || !field.isConnected || query !== control.getTextboxValue() ||
        group !== (control.moleculeGroup || "")) return done([]);
    forgetPickerSuggestions(control);
    control.$dropdown_content[0].removeAttribute("aria-busy");
    if (responseOK) {
      control.loadedSearches[query] = true;
      if (!groups.includes(group)) control.moleculeGroup = "";
      moleculeTypeShortcuts(control, groups);
    }
    // The server matched aliases and kept the protein-first order. Sifter also
    // checks this field locally before it shows the returned options.
    done(options.map(option => ({ ...option, search: query })));
    field.querySelector(".pdb-molecule-status").textContent =
      responseOK && !options.length && !query.trim() && control.items.length ? "No more molecules to add." : "";
    if (!options.length) {
      control.refreshOptions(false);
      control.close();
    }
  }

  $(document).on("change", "#pdb_molecules", function() {
    const control = this.selectize;
    const clear = document.getElementById("pdb-molecules-clear");
    if (clear) clear.hidden = !control?.items.length;
    if (control) {
      this.closest(".pdb-molecule-field").querySelector(".pdb-molecule-status").textContent = "";
      control.moleculeRequest?.abort();
      forgetPickerSuggestions(control);
      control.refreshOptions(false);
      control.onSearchChange(control.$control_input.val() || "");
    }
  });
  $(document).on("click", "#pdb-molecules-clear", () => {
    const control = document.getElementById("pdb_molecules")?.selectize;
    if (control) {
      control.moleculeGroup = "";
      control.setTextboxValue("");
      control.clear();
    }
  });
  Shiny.addCustomMessageHandler("pdbMatches", ({isoform, selected, ids}) => {
    const menu = document.getElementById("experimental_pdb");
    const filter = document.getElementById("pdb_molecules")?.selectize;
    if (!menu?.selectize || !filter || document.getElementById("selected_isoforms")?.value !== isoform ||
        document.getElementById("structure_source").value !== "experimental" ||
        menu.closest("[data-structure-isoform]")?.dataset.structureIsoform !== isoform ||
        filter.items.length !== selected.length || !selected.every(id => filter.items.includes(id))) return;
    const previous = menu.value;
    const next = ids.includes(previous) ? previous : ids[0] || "";
    menu.dataset.noMatches = String(!ids.length);
    setSourceOptions(menu, Object.fromEntries(ids.map(id => [id, id])), next, !ids.length);
    if (next !== previous) $(menu).trigger("change");
    if (!ids.length) {
      revision++;
      invalidate();
      setModelStatus("No PDB entry contains all selected molecules. Remove a molecule or clear the filter.");
    }
  });

  $(document).on("shiny:inputchanged", event => {
    // The figure uses the validated coordinates in NGL. The app has no R inputs
    // for the widget's duplicate PDB text or its residue and chain arrays.
    if (["NGL_plot_PDB", "NGL_plot_sequence", "NGL_plot_resno", "NGL_plot_chainname"].includes(event.name))
      event.preventDefault();
    if (event.name === "selected_isoforms" && event.value &&
        document.getElementById("structure_source")?.dataset.isoform !== event.value) checkSources(event.value);
  });
  function complexLabel(model) {
    const target = model.gene + " (chain " + model.chain + ")";
    return model.partners.length ? target + " with " + model.partners.join(", ") : target;
  }

  function partnerSurfaceLabel(model) {
    if (model.partialChain) return "White surfaces show the rest of the deposited structure.";
    if (model.hasNucleic) return model.partners?.length
      ? "White surfaces show other protein and nucleic acid chains."
      : "White surfaces show nucleic acid chains.";
    if (!model.partners?.length) return "";
    if (model.source !== "hpa" || model.partners.length !== 1 || !model.partner)
      return "White surfaces show other protein chains.";
    return model.partner === model.gene
      ? "The white surface shows a second copy of " + model.gene + "."
      : "The white surface shows " + model.partner + ".";
  }

  function correlationTitle(model) {
    return model.gene + " Median MS–Olink correlation";
  }

  function showStructureKey(model) {
    const partner = partnerSurfaceLabel(model);
    document.getElementById("structure-key-target").textContent = correlationTitle(model);
    document.getElementById("structure-key-partner-text").textContent = partner;
    document.getElementById("structure-key-partners").hidden = !partner;
    document.getElementById("structure-key-ligands").hidden = !model.hasLigands;
    document.getElementById("structure-key").setAttribute("aria-hidden", "false");
  }

  function addChainCredit(container, link, model) {
    const group = document.createElement("div");
    group.className = "structure-credit-group";
    const row = document.createElement("div");
    row.className = "structure-credit-row";
    const more = document.createElement("button");
    more.type = "button";
    more.className = "structure-credit-more";
    more.textContent = "View all chains";
    more.hidden = true;
    const panel = document.createElement("div");
    panel.id = "structure-chain-details";
    panel.className = "structure-chain-details";
    panel.tabIndex = 0;
    panel.setAttribute("role", "region");
    panel.setAttribute("aria-label", "Full protein chain list");
    const target = model.gene + " (chain " + model.chain + ")";
    const heading = document.createElement("strong");
    heading.textContent = target;
    const list = document.createElement("ul");
    for (const partner of model.partners) {
      const item = document.createElement("li");
      item.textContent = partner;
      list.append(item);
    }
    panel.append(heading, list);
    row.append(link, more);
    group.append(row, panel);
    container.append(group);
    more.setAttribute("aria-controls", panel.id);

    let pinned = false;
    function display(open) {
      panel.hidden = !open;
      more.setAttribute("aria-expanded", String(open));
      if (!open) pinned = false;
    }
    function fit() {
      // Compare the full link to the entire row, including the disclosure's space.
      more.hidden = link.scrollWidth <= row.clientWidth + 1;
      if (more.hidden) {
        display(false);
        link.removeAttribute("aria-label");
      } else {
        link.setAttribute("aria-label", (model.pdb ? "PDB " + model.pdb : "Human Protein Atlas AF3") + " · " + target);
      }
    }
    display(false);
    fit();
    // Fit the disclosure after layout, using the available caption width.
    let fitFrame = 0;
    const observer = new ResizeObserver(() => {
      if (!fitFrame) fitFrame = requestAnimationFrame(() => { fitFrame = 0; fit(); });
    });
    observer.observe(container);
    document.fonts?.ready.then(() => { if (group.isConnected) fit(); });
    group.onpointerenter = event => { if (!more.hidden && event.pointerType === "mouse") display(true); };
    group.onpointerleave = () => { if (!pinned && !group.contains(document.activeElement)) display(false); };
    group.addEventListener("focusin", () => { if (!more.hidden) display(true); });
    group.addEventListener("focusout", event => { if (!pinned && !group.contains(event.relatedTarget)) display(false); });
    more.onclick = event => {
      pinned = !pinned; display(pinned);
      if (event.isTrusted) countInteraction("chain_list", pinned ? "open" : "close");
    };
    const outside = event => { if (!panel.hidden && !group.contains(event.target)) display(false); };
    const escape = event => {
      if (event.key !== "Escape" || panel.hidden) return;
      if (panel.contains(document.activeElement)) more.focus();
      display(false);
    };
    document.addEventListener("pointerdown", outside, true);
    document.addEventListener("keydown", escape);
    releaseCredit = () => {
      observer.disconnect();
      cancelAnimationFrame(fitFrame);
      document.removeEventListener("pointerdown", outside, true);
      document.removeEventListener("keydown", escape);
    };
  }

  function showCredit(model) {
    const el = document.getElementById("structure-model-credit");
    if (el.firstChild) return;
    let label = model.source === "afdb" ? "AlphaFold2 (EBI) · " + model.isoform :
      model.source === "af3" ? "AlphaFold3" : "PDB model";
    if (model.source === "hpa" || model.source === "experimental") {
      label = (model.pdb ? "PDB " + model.pdb : "Human Protein Atlas AF3") + " · " + complexLabel(model);
    }
    const url = model.source === "hpa" ? model.page :
      model.source === "experimental" ? "https://www.rcsb.org/structure/" + model.pdb :
      model.source === "afdb" ? "https://alphafold.ebi.ac.uk/entry/" + model.isoform : null;
    if (!url) { el.textContent = label; return; }
    const link = document.createElement("a");
    link.href = url;
    link.target = "_blank";
    link.rel = "noopener noreferrer";
    link.textContent = label;
    if (model.mappingLabel) {
      link.title = model.mappingLabel;
      link.setAttribute("aria-description", model.mappingLabel);
    }
    if (model.source === "experimental" && model.partners?.length) addChainCredit(el, link, model);
    else el.append(link);
    if (model.source === "hpa") el.append((model.partnerId ? " · " + model.partnerId : "") + " · CC BY-NC-SA 4.0");
  }

  // PDB uses a blank for no insertion. mmCIF also permits "." and "?".
  function insertionCode(residue) {
    return [".", "?"].includes(residue.inscode) ? "" : residue.inscode;
  }

  function ligandGeometry(structure, contents, format, metadata, positions) {
    const solvents = new Set(metadata.solvents), sugars = new Set(metadata.sugars);
    const linked = new Set(), anchors = new Set(), covalent = new Map();
    const neighbors = new Map(), attachments = new Map();
    function connect(map, from, to) {
      if (!map.has(from)) map.set(from, new Set());
      map.get(from).add(to);
    }
    const atomA = structure.getAtomProxy(), atomB = structure.getAtomProxy();
    function contact(i, j, coordination = false) {
      if (i === undefined || j === undefined) return;
      atomA.index = i; atomB.index = j;
      if (atomA.residueIndex === atomB.residueIndex || atomA.isWater() || atomB.isWater()) return;
      if (["H", "D"].includes(atomA.element) || ["H", "D"].includes(atomB.element)) return;
      const polymerA = atomA.isProtein() || atomA.isNucleic(), polymerB = atomB.isProtein() || atomB.isNucleic();
      if (polymerA && polymerB) return;
      linked.add(atomA.residueIndex); linked.add(atomB.residueIndex);
      if (coordination || atomA.isMetal() || atomB.isMetal()) return;
      if (polymerA) anchors.add(atomA.residueIndex);
      if (polymerB) anchors.add(atomB.residueIndex);
      const a = atomA.residueIndex, b = atomB.residueIndex;
      if (!polymerA && !polymerB) {
        connect(neighbors, a, b); connect(neighbors, b, a);
      }
      if (polymerA) connect(attachments, b, a);
      if (polymerB) connect(attachments, a, b);
      covalent.set(Math.min(i, j) + ":" + Math.max(i, j), [i, j]);
    }

    // Resolve only deposited connections, in the displayed asymmetric unit.
    const endpoints = new Map(), bonds = [];
    const clean = value => value == null || value === "." || value === "?" ? "" : String(value).trim();
    function endpoint(chain, number, insertion, residue, atom, alt) {
      const key = [clean(chain), clean(number), clean(insertion), clean(residue)].join("|");
      if (!endpoints.has(key)) endpoints.set(key, []);
      const end = { atom: clean(atom).replace(/^"|"$/g, ""), alt: clean(alt), indices: [] };
      endpoints.get(key).push(end);
      return end;
    }
    if (format === "cif") {
      const links = structure.extraData.cif?.struct_conn;
      for (let i = 0; i < (links?.id?.length || 0); i++) {
        const type = links.conn_type_id[i];
        if (!/^(covale|disulf|metalc)/i.test(type)) continue;
        const ends = [1, 2].map(n => {
          const p = "ptnr" + n + "_";
          const symmetry = clean(links[p + "symmetry"]?.[i]);
          if (symmetry && symmetry !== "1_555") return null;
          return endpoint(links[p + "auth_asym_id"]?.[i], links[p + "auth_seq_id"][i],
            links["pdbx_" + p + "PDB_ins_code"]?.[i], links[p + "label_comp_id"][i],
            links[p + "label_atom_id"][i], links["pdbx_" + p + "label_alt_id"]?.[i]);
        });
        if (ends.every(Boolean)) bonds.push([...ends, type === "metalc"]);
      }
    } else {
      for (const [line] of contents.matchAll(/^LINK  [^\r\n]*/gm)) {
        const local = [line.slice(59, 65), line.slice(66, 72)].every(s => !s.trim() || s.trim() === "1555");
        if (!local) continue;
        const ends = [0, 30].map(p => endpoint(line[p + 21], line.slice(p + 22, p + 26), line[p + 26],
          line.slice(p + 17, p + 20), line.slice(p + 12, p + 16), line[p + 16]));
        bonds.push(ends);
      }
      // Legacy PDB also records ligand bonds by five-column atom serials.
      const serials = structure.atomStore.serial;
      const bySerial = new Int32Array(100000);
      for (let i = 0; i < structure.atomStore.count; i++) bySerial[serials[i]] = i + 1;
      for (const [line] of contents.matchAll(/^CONECT[^\r\n]*/gm)) {
        const a = bySerial[Number(line.slice(6, 11))];
        if (!a) continue;
        for (let pos = 11; pos < 31; pos += 5) {
          const serial = line.slice(pos, pos + 5).trim();
          const b = serial && bySerial[Number(serial)];
          if (b) contact(a - 1, b - 1);
        }
      }
    }
    if (bonds.length) {
      structure.eachResidue(r => {
        const ends = endpoints.get([r.chainname, r.resno, insertionCode(r), r.resname].join("|"));
        if (ends) r.eachAtom(a => {
          for (const end of ends) if (a.atomname === end.atom && (!end.alt || a.altloc === end.alt)) end.indices.push(a.index);
        });
      });
      for (const [a, b, coordination] of bonds) for (const i of a.indices) for (const j of b.indices) {
        atomA.index = i; atomB.index = j;
        if (!a.alt && !b.alt && atomA.altloc && atomB.altloc && atomA.altloc !== atomB.altloc) continue;
        contact(i, j, coordination);
      }
    }
    // Follow the complete deposited sugar branch even when the PDB gives it a
    // separate chain. Only a bond to a mapped protein residue makes it a query glycan.
    const queryGlycans = { atoms: [], missingBonds: [] };
    const otherGlycans = { atoms: [], missingBonds: [] };
    const otherLigands = { atoms: [], missingBonds: [] };
    const groups = new Map(), visited = new Set();
    structure.eachResidue(r => {
      if (visited.has(r.index) || (!r.isSaccharide() && !sugars.has(r.resname))) return;
      const branch = [r.index], parents = new Set();
      visited.add(r.index);
      for (let i = 0; i < branch.length; i++) {
        for (const parent of attachments.get(branch[i]) || []) parents.add(parent);
        for (const next of neighbors.get(branch[i]) || []) if (!visited.has(next)) {
          visited.add(next); branch.push(next);
        }
      }
      const group = [...parents].some(id => positions[id] !== undefined) ? queryGlycans : otherGlycans;
      for (const id of branch) groups.set(id, group);
      for (const id of parents) groups.set(id, positions[id] !== undefined ? queryGlycans : otherGlycans);
    });
    structure.eachResidue(r => {
      if (r.isWater() || (solvents.has(r.resname) && !linked.has(r.index))) return;
      // Follow a linked side chain all the way to its backbone attachment.
      if ((r.isProtein() || r.isNucleic()) && !anchors.has(r.index)) return;
      const group = groups.get(r.index) || otherLigands;
      r.eachAtom(a => { if (a.element !== "H" && a.element !== "D") group.atoms.push(a.index); });
    });
    for (const [i, j] of covalent.values()) {
      atomA.index = i; atomB.index = j;
      const a = groups.get(atomA.residueIndex) || otherLigands, b = groups.get(atomB.residueIndex) || otherLigands;
      if (a !== b || !atomA.hasBondTo(atomB)) {
        const group = a === queryGlycans ? b : a;
        group.missingBonds.push([i, j]);
      }
    }
    for (const group of [queryGlycans, otherGlycans, otherLigands]) {
      group.selection = group.atoms.length ? "@" + group.atoms.join(",") : "";
      delete group.atoms;
    }
    return { queryGlycans, otherGlycans, otherLigands };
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
        if (residue.resno !== residue.index + 1 || insertionCode(residue) || letter !== sequence[residue.index] ||
            ca === undefined || ca < 0) {
          throw new Error("the coordinates or residue numbering differ from the app FASTA");
        }
      });
      const source = database ? "afdb" : (markedPdb || format === "cif" ? "af3" : "pdb");
      return { source, atomCount: parsed.atomStore.count };
    } finally {
      parsed.dispose();
    }
  }

  async function mappedCoordinates(contents, format, metadata, accession, sequence, experimental) {
    const parsed = await NGL.autoLoad(new Blob([contents]), { ext: format, firstModelOnly: true });
    const positions = {};
    const otherChains = new Map();
    let hasNucleic = false, hasLigands = false;
    let count = 0;
    let chainLength = 0;
    try {
      if (!/^[A-Za-z0-9]+$/.test(metadata.chain)) throw new Error("unsupported chain identifier");
      parsed.eachResidue(residue => {
        if (residue.modelIndex !== 0) return;
        if (!residue.isProtein()) {
          if (residue.isNucleic()) hasNucleic = true;
          else if (!residue.isWater()) hasLigands = true;
          return;
        }
        if (residue.chainname !== metadata.chain) {
          if (!otherChains.has(residue.chainname)) {
            const description = residue.entity?.description;
            const name = description && ![".", "?"].includes(description) ? description : "Protein";
            const ids = metadata.chainAccessions?.[residue.chainname];
            otherChains.set(residue.chainname, ids ? name + " [" + ids + "]" : name);
          }
          return;
        }
        chainLength++;
        const insertion = insertionCode(residue);
        const position = experimental ? metadata.positions[residue.resno + "^" + insertion] : residue.resno;
        if (!position || position > sequence.length) return;
        const ca = residue.getAtomIndexByName("CA");
        const letter = residue.resname === "SEC" ? "U" : residue.getResname1();
        if (letter !== sequence[position - 1] || ca === undefined || ca < 0) return;
        if (!experimental && (insertion || position !== count + 1)) return;
        positions[residue.index] = position;
        count++;
      });
      if (!count || (!experimental && (count !== sequence.length || chainLength !== sequence.length))) {
        throw new Error("the selected chain does not match " + accession);
      }
      const partners = [];
      const partnerIds = [];
      for (const [chain, protein] of Object.entries(metadata.partners || {})) {
        if (!otherChains.has(chain)) continue;
        const name = metadata.names?.[protein.gene];
        partners.push(name && name !== protein.gene ? name + " (" + protein.gene + ", chain " + chain + ")" :
          protein.gene + " (chain " + chain + ")");
        if (protein.id) partnerIds.push(protein.id);
        otherChains.delete(chain);
      }
      const groups = new Map();
      otherChains.forEach((name, chain) => {
        if (!groups.has(name)) groups.set(name, []);
        groups.get(name).push(chain);
      });
      groups.forEach((chains, name) => partners.push(name + " (" + (chains.length === 1 ? "chain " : "chains ") + chains.join(", ") + ")"));
      let partial = "";
      if (experimental && metadata.preferred === false && count < chainLength) {
        // Use the smaller atom set so a near-complete splice variant also stays compact.
        const exclude = count > chainLength / 2, indices = [];
        parsed.eachResidue(r => {
          if (r.modelIndex || r.chainname !== metadata.chain || !r.isProtein() || Boolean(positions[r.index]) === exclude) return;
          for (let i = r.atomOffset; i < r.atomOffset + r.atomCount; i++) indices.push(i);
        });
        partial = (exclude ? "not " : "") + "@" + indices.join(",");
      }
      const ligands = hasLigands ? ligandGeometry(parsed, contents, format, metadata, positions) : null;
      return { contents, format, source: experimental ? "experimental" : "hpa", positions, metadata,
        partial, mappedCount: new Set(Object.values(positions)).size,
        atomCount: parsed.atomStore.count, hasNucleic, ligands, partners, partnerId: [...new Set(partnerIds)].join(", ") };
    } finally { parsed.dispose(); }
  }

  function readCoordinates(x) {
    const { modelFiles, databaseUrl, experimentalUrl, hpa, sequence, snapshot } = x;
    const { mode, isoform: accession } = snapshot;
    const key = JSON.stringify([modelFiles, databaseUrl, experimentalUrl, hpa, mode, accession, sequence]);
    if (coordinateRequest?.key === key) return coordinateRequest.promise;
    coordinateRequest?.controller.abort();
    const controller = new AbortController();
    const request = { key, controller };
    coordinateRequest = request;
    request.promise = (async () => {
      let problem;
      const sources = [];
      if (mode === "auto" || mode === "local")
        sources.push(...modelFiles.filter(file => file.available !== false && (mode === "auto" || file.af3)));
      if (mode === "hpa" && hpa) sources.push({ url: hpa.url, hpa: true });
      if ((mode === "auto" || mode === "afdb") && databaseUrl) sources.push({ url: databaseUrl, database: true });
      if (mode === "experimental") sources.push({ url: experimentalUrl, experimental: true });
      for (const file of sources) {
        try {
          const names = file.hpa && fetch(hpa.labelsUrl, {mode: "same-origin", signal: controller.signal})
            .then(response => response.ok ? response.json() : {}).catch(() => ({}));
          const response = await fetch(file.url, { mode: "same-origin", signal: controller.signal });
          if (response.status === 404) continue;
          if (!response.ok) throw new Error(file.database ? "AlphaFold DB is unavailable" :
            file.experimental ? "PDBe is unavailable" : "HTTP " + response.status);
          if (file.experimental) {
            const metadata = await response.json();
            // Resolve the PDB ID through NGL's built-in RCSB datasource. Read
            // it once so filters can reuse the same in-memory coordinates.
            const pdbUrl = new URL(NGL.getDataInfo("rcsb://" + metadata.pdb + ".pdb").src, location.href);
            pdbUrl.protocol = "https:";
            const readEntry = async (url, ext) => {
              const coords = await fetch(url, { signal: controller.signal });
              if (!coords.ok) throw new Error("RCSB returned HTTP " + coords.status);
              return mappedCoordinates(await coords.text(), ext, metadata, accession, sequence, true);
            };
            try {
              return await readEntry(pdbUrl.href, "pdb");
            } catch (error) {
              if (controller.signal.aborted) throw error;
              // Entries with no legacy PDB use the RCSB ModelServer's coordinate mmCIF.
              const url = "https://models.rcsb.org/v1/" + metadata.pdb.toLowerCase() + "/full?encoding=cif";
              return await readEntry(url, "cif");
            }
          }
          const format = file.format || (response.headers.get("content-type")?.includes("mmcif") ? "cif" : "pdb");
          const contents = await response.text();
          if (file.hpa) return await mappedCoordinates(contents, "cif", { ...hpa, names: await names }, accession, sequence, false);
          return { contents, format, ...await validateModel(contents, format, accession, sequence, file.database) };
        } catch (error) {
          if (controller.signal.aborted) throw error;
          problem = error;
        }
      }
      if (!problem && mode === "auto") {
        const others = [availableSources.experimental, availableSources.hpa].filter(Boolean);
        throw new Error(others.length ? "No matching monomer is available for " + accession + ". Select " +
          others.join(" or ") + " to view a structure." : "No matching structure is available for " + accession + ".");
      }
      const kind = {local: "AlphaFold3 model", hpa: "Human Protein Atlas complex",
        experimental: "experimental PDB structure", afdb: "AlphaFold2 (EBI) model"};
      throw new Error(problem ? "Could not display the structure for " + accession + " (" + problem.message + ")." :
        "No matching " + kind[mode] + " is available for " + accession + ".");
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
    if (x.structureMessage) throw new Error(x.structureMessage);
    setModelStatus("Loading structure…", true);
    const file = await readCoordinates(x);
    if (!active()) return;
    // Let the installed NGLVieweR binding render the selected file with the original styles and hooks.
    const loaded = { ...structure, type: "file", data: file.contents, file_ext: file.format };
    const snapshot = { ...x.snapshot, source: file.source };
    if (file.positions) {
      const { chain, partner, page, pdb, model } = file.metadata;
      Object.assign(snapshot, { chain, partner, page, pdb, model, partners: file.partners,
        partnerId: file.partnerId, hasNucleic: file.hasNucleic,
        hasLigands: Boolean(file.ligands && Object.values(file.ligands).some(group => group.selection)) });
      const target = "protein and :" + chain + " and /0" + (file.partial ? " and (" + file.partial + ")" : "");
      if (file.source === "experimental") {
        loaded.zoomMove = { ...loaded.zoomMove, center: target, zoom: target };
        snapshot.partialChain = Boolean(file.partial);
        if (file.metadata.preferred === false) {
          const assigned = file.metadata.chainAccessions?.[chain];
          snapshot.mappingLabel = file.mappedCount + "/" + x.sequence.length + " residues of " + snapshot.isoform +
            " mapped" + (assigned ? " to " + assigned : " to this chain");
        }
      }
      const types = [...loaded.addRepresentation.type];
      const layers = loaded.addRepresentation.values.map((layer, i) => {
        const unmapped = i === 0 ? 0xE6E8EB : 0xD9DDE2;
        const color = NGL.ColormakerRegistry.addScheme(function() {
          this.atomColor = atom => {
            const hex = x.residueColors[file.positions[atom.residueIndex] - 1];
            const shade = i === 1 && hex ? (x.surfaceColors?.[hex] || hex) : hex;
            return shade ? parseInt(shade.slice(1), 16) : unmapped;
          };
        });
        return { ...layer, sele: target, color };
      });
      function addSticks(group, name) {
        if (!group?.selection) return;
        const sticks = { color: "#FFFFFF", radiusSize: 0.13, opacity: 0.45, quality: "low", disablePicking: true };
        types.push("ball+stick");
        layers.push({ ...sticks, name, sele: group.selection, aspectRatio: 1.3 });
        if (group.missingBonds.length) {
          types.push("distance");
          layers.push({ ...sticks, name: name + " bonds", atomPair: group.missingBonds,
            labelVisible: false, useCylinder: true });
        }
      }
      addSticks(file.ligands?.queryGlycans, "Glycans attached to " + snapshot.gene);
      snapshot.queryGlycanLayers = layers.length - 2;
      if (file.partners.length || file.hasNucleic || file.partial) {
        types.push("surface");
        layers.push({ ...layers[1], name: "Other chains", sele: "/0 and (protein or nucleic) and not (" + target + ")",
          color: "#FFFFFF", opacity: 0.40 });
      }
      addSticks(file.ligands?.otherGlycans, "Other glycans");
      addSticks(file.ligands?.otherLigands, "Other ligands and ions");
      if (layers.length > 2) layers[1] = { ...layers[1], side: "front", depthWrite: true };
      loaded.addRepresentation = { ...loaded.addRepresentation, type: types, values: layers };
    }
    if (compactDisplay() && file.atomCount > 10000) {
      const reps = loaded.addRepresentation;
      loaded.addRepresentation = { ...reps, values: reps.values.map((layer, i) =>
        reps.type[i] === "surface" ? { ...layer, quality: "low", scaleFactor: 1 } :
          reps.type[i] === "cartoon" ? { ...layer, quality: "medium" } : layer) };
    }
    snapshot.layerCount = loaded.addRepresentation.values.length;
    await event.binding.onValueChange({ ...event.value, x: { ...x, snapshot,
      positionMap: file.positions, structures: [loaded] } });
  }

  function layersReady(stage) {
    const layers = stage.compList[0]?.reprList;
    return view?.stage === stage && stage.compList.length === 1 && layers?.length === view.model.layerCount && layers.every(layer =>
      layer.repr.tasks.count === 0 && layer.repr.bufferList.length > 0
    );
  }

  function viewReady() {
    return view && (view.model.layerCount <= 2 || view.depthOrdered) && layersReady(view.stage) &&
      view.stage.compList[0].reprList[0].repr.colorScheme === view.ribbon.color &&
      matchesSelection(view.model) && !document.getElementById("structure_source").disabled;
  }

  function canExport() {
    return viewReady() && !document.querySelector("#alphafold_warn .alert");
  }
  new MutationObserver(() => { button().disabled = exporting || !canExport(); })
    .observe(document.getElementById("alphafold_warn"), { childList: true });

  function canHover(stage, ribbon) {
    return view?.stage === stage && view.ribbon === ribbon && canExport() &&
      !document.getElementById("structure-status-text").textContent;
  }

  function updateButton() {
    if (view && view.model.layerCount > 2 && !view.depthOrdered && layersReady(view.stage)) {
      // The opaque ribbon draws first. Its attached glycans precede its shell,
      // then partner surfaces (NGL order 3) mask the remaining molecules.
      for (const [i, layer] of view.stage.compList[0].reprList.entries()) {
        const repr = layer.repr;
        if (i !== 1 && repr.type !== "ball+stick" && repr.type !== "distance") continue;
        let order = 4;
        if (i === 1) order = 1;
        else if (i < 2 + view.model.queryGlycanLayers) order = 0;
        repr.bufferList.forEach(buffer => buffer.group.traverse(mesh => {
          if (mesh.isMesh) mesh.renderOrder = order;
        }));
      }
      view.depthOrdered = true;
      view.stage.viewer.requestRender();
      return;
    }
    button().disabled = exporting || !canExport();
    if (viewReady()) {
      showCredit(view.model);
      showStructureKey(view.model);
      setModelStatus("");
      view.stage.viewer.signals.rendered.remove(updateButton);
    }
  }

  function invalidate() {
    if (view) {
      const tooltip = view.stage.viewer.container.myTooltip;
      if (tooltip) tooltip.style.display = "none";
      view.stage.viewer.signals.rendered.remove(updateButton);
    }
    view = null;
    releaseCredit?.();
    releaseCredit = null;
    document.getElementById("structure-model-credit").replaceChildren();
    document.getElementById("structure-key").setAttribute("aria-hidden", "true");
    button().disabled = true;
  }

  function trackComponent(component) {
    // Release the model-specific correlation schemes when their component is disposed.
    component.signals.representationAdded.add(layer => {
      const scheme = layer.repr.colorScheme;
      if (scheme !== "uniform") component.signals.disposed.addOnce(() => NGL.ColormakerRegistry.removeScheme(scheme));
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
        if (stage.compList.includes(component)) stage.removeComponent(component);
        updateButton();
      });
    });
  }

  function bind(stage, model, ribbon) {
    if (!matchesSelection(model)) return false;
    invalidate();
    view = { stage, model, ribbon };
    stage.signals.componentAdded.add(trackComponent);
    stage.viewer.signals.rendered.add(updateButton);
    updateButton();
    return true;
  }

  function figureSource(model) {
    switch (model.source) {
      case "hpa":
        return { filename: "HPA_" + model.partner, credit: "Human Protein Atlas · CC BY-NC-SA 4.0",
          provenance: [model.page, model.model, complexLabel(model), "https://creativecommons.org/licenses/by-nc-sa/4.0/"].join("\n") };
      case "experimental":
        return { filename: "PDB_" + model.pdb, credit: "PDB " + model.pdb + " · chain " + model.chain,
          provenance: ["UniProt mapping from PDBe SIFTS", model.mappingLabel, "https://www.rcsb.org/structure/" + model.pdb].filter(Boolean).join("\n") };
      case "af3":
        return { filename: "AlphaFold3", credit: "AlphaFold3 · Abramson et al. (2024)",
          provenance: "https://doi.org/10.1038/s41586-024-07487-w\nhttps://github.com/google-deepmind/alphafold3/blob/main/OUTPUT_TERMS_OF_USE.md" };
      case "afdb":
        return { filename: "AlphaFold2_EBI", credit: "AlphaFold2 · EMBL-EBI · CC BY 4.0",
          provenance: "https://alphafold.ebi.ac.uk/entry/" + model.isoform + "\nhttps://creativecommons.org/licenses/by/4.0/" };
      default:
        return { filename: "PDB", credit: "", provenance: "" };
    }
  }

  // A standard PNG Description keeps model IDs and source links with a shared figure.
  function includeDescription(png, text) {
    const data = new TextEncoder().encode("iTXtDescription\0\0\0\0\0" + text);
    const chunk = new Uint8Array(data.length + 8);
    const fields = new DataView(chunk.buffer);
    fields.setUint32(0, data.length - 4);
    chunk.set(data, 4);
    let crc = 0xffffffff;
    for (const byte of data) {
      crc ^= byte;
      for (let bit = 0; bit < 8; bit++) crc = (crc >>> 1) ^ ((crc & 1) ? 0xedb88320 : 0);
    }
    fields.setUint32(chunk.length - 4, ~crc);
    // Canvas-generated PNGs end in the fixed 12-byte IEND chunk.
    return new Blob([png.slice(0, -12), chunk, png.slice(-12)], { type: "image/png" });
  }

  async function drawFigure(blob, model, source) {
    const image = new Image();
    const url = URL.createObjectURL(blob);
    try {
      image.src = url;
      await image.decode();
      const canvas = document.createElement("canvas");
      canvas.width = Math.max(image.width, 560);
      const partner = partnerSurfaceLabel(model);
      const ligand = model.hasLigands ? document.getElementById("structure-key-ligand-text").textContent : "";
      const partnerHeight = 30 * (Number(Boolean(partner)) + Number(Boolean(ligand)));
      canvas.height = image.height + 124 + partnerHeight + (source.credit ? 30 : 0);
      const ctx = canvas.getContext("2d");
      const center = canvas.width / 2;
      ctx.fillStyle = "white";
      ctx.fillRect(0, 0, canvas.width, canvas.height);
      ctx.fillStyle = "#171717";
      ctx.textAlign = "center";
      ctx.drawImage(image, center - image.width / 2, 0);

      const top = image.height + 38;
      const width = Math.min(canvas.width - 112, 520);
      const left = center - width / 2;
      const gradient = ctx.createLinearGradient(left, 0, left + width, 0);
      model.palette.forEach((color, i) => gradient.addColorStop(i / (model.palette.length - 1), color));
      ctx.font = "22px Helvetica, Arial, sans-serif";
      ctx.fillText(correlationTitle(model), center, top - 12, canvas.width - 48);
      ctx.fillStyle = gradient;
      ctx.fillRect(left, top, width, 14);
      ctx.fillStyle = "#171717";
      ctx.font = "18px Helvetica, Arial, sans-serif";
      [-1, -0.5, 0, 0.5, 1].forEach((tick, i) => {
        ctx.fillText(String(tick), left + width * i / 4, top + 39);
      });
      ctx.textAlign = "left";
      const labels = ["Gray ribbon segments have no mapped value.", partner, ligand].filter(Boolean);
      labels.forEach((label, i) => {
        const y = top + 70 + i * 30;
        const left = center - (ctx.measureText(label).width + 30) / 2;
        ctx.beginPath();
        if (i === 0) ctx.rect(left, y - 4, 20, 6);
        else if (label === ligand) {
          ctx.rect(left + 2, y - 1, 16, 2);
          ctx.moveTo(left + 6, y); ctx.arc(left + 3, y, 3, 0, Math.PI * 2);
          ctx.moveTo(left + 21, y); ctx.arc(left + 18, y, 3, 0, Math.PI * 2);
        } else ctx.ellipse(left + 10, y, 10, 6, 0, 0, Math.PI * 2);
        ctx.fillStyle = i === 0 ? "#E6E8EB" : "#FFFFFF";
        ctx.fill();
        ctx.strokeStyle = "#A8AEB6";
        ctx.stroke();
        ctx.fillStyle = "#4a4a4a";
        ctx.fillText(label, left + 30, y + 5);
      });
      if (source.credit) {
        ctx.textAlign = "center";
        ctx.font = "16px Helvetica, Arial, sans-serif";
        ctx.fillText(source.credit, center, top + 102 + partnerHeight, canvas.width - 32);
      }
      const png = await new Promise((resolve, reject) => {
        canvas.toBlob(png => png ? resolve(png) : reject(new Error("PNG encoding failed")), "image/png");
      });
      return includeDescription(png, [model.gene, model.isoform, source.credit, source.provenance].filter(Boolean).join("\n"));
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
      const compact = compactDisplay();
      const image = await stage.viewer.makeImage({ factor: compact ? 1 : 2, antialias: !compact, transparent: false });
      if (view !== captured || !canExport()) return;
      const source = figureSource(model);
      const png = await drawFigure(image, model, source);
      if (view === captured && canExport()) {
        const filename = ["PeptAffinity", model.gene, model.isoform, source.filename].join("_").replace(/[^A-Za-z0-9._-]+/g, "_");
        // The widget's Safari downloader copies the entire PNG to a base64 URL.
        const url = URL.createObjectURL(png);
        const link = document.createElement("a");
        link.href = url;
        link.download = filename + ".png";
        document.body.append(link);
        link.click();
        link.remove();
        setTimeout(() => URL.revokeObjectURL(url), 1000);
        if (model.source !== "experimental") Shiny.setInputValue("alphafold_png_saved", 1, { priority: "event" });
      }
    } catch (error) {
      if (view === captured) Shiny.notifications.show({ html: "The structure PNG could not be saved. Please try again.", type: "error" });
    } finally {
      if (view === captured && spinning && spinSwitch.checked === spinWasChecked) stage.setSpin(true);
      exporting = false;
      updateButton();
    }
  }

  function cancelCoordinates() {
    coordinateRequest?.controller.abort();
    coordinateRequest = null;
  }

  $(document).on("shiny:error", "#NGL_plot", event => {
    revision++;
    invalidate();
    setModelStatus(event.error?.message || "The structure could not be displayed.");
  });
  $(document).on("shiny:value", "#NGL_plot", event => {
    if (!event.binding || !event.value?.x?.snapshot) return;
    event.preventDefault();
    if (!matchesSelection(event.value.x.snapshot)) return;
    const current = ++revision;
    invalidate();
    loadSelection(event, current).catch(error => {
      if (revision === current && matchesSelection(event.value.x.snapshot)) {
        setModelStatus(error.message);
      }
    });
  });
  $(document).on("click", "#structure_snapshot", download);
  $(document).on("change", "#structure_source, #hpa_partner, #experimental_pdb", () => {
    updateDetailLayout();
    Shiny.setInputValue("structure_selection_version", ++selectionVersion);
    revision++;
    cancelCoordinates();
    invalidate();
    setModelStatus("Loading structure…", true);
  });
  return { bind, layersReady, canHover, loadMolecules };
})();

(function () {
  'use strict';

  var dataAvailable = false;
  var downloadsAvailable = false;
  var downloadIds = ['download_ritable', 'download_zlogtable'];
  var downloadUrls = {};
  var metadataTimers = new Map();

  function cancelMetadataUpdate(el) {
    if (!metadataTimers.has(el)) return;
    window.clearTimeout(metadataTimers.get(el));
    metadataTimers.delete(el);
  }

  function cancelMetadataUpdates() {
    metadataTimers.forEach(function (timer) { window.clearTimeout(timer); });
    metadataTimers.clear();
  }

  // Keep the standard text binding's values and server updates, but replace
  // blur-to-apply for the analyte name and units with a pause or immediate Enter.
  var textBinding = Shiny.inputBindings.getBindings().find(function (entry) {
    return entry.binding.name === 'shiny.textInput';
  }).binding;
  var metadataBinding = Object.create(textBinding);
  metadataBinding.find = function (scope) {
    return window.jQuery(scope).find('#parameter_label, #parameter_units');
  };
  metadataBinding.getRatePolicy = function () { return null; };
  metadataBinding.subscribe = function (el, callback) {
    var composing = false;
    var input = window.jQuery(el);
    el.title = 'Applied after a 1-second typing pause. Press Enter to apply immediately.';

    function scheduleUpdate() {
      cancelMetadataUpdate(el);
      if (composing || !dataAvailable) return;
      metadataTimers.set(el, window.setTimeout(function () {
        metadataTimers.delete(el);
        if (dataAvailable && el.isConnected) callback(false);
      }, 1000));
    }

    input.on('input.verifMetadata', scheduleUpdate);
    input.on('compositionstart.verifMetadata', function () {
      composing = true;
      cancelMetadataUpdate(el);
    });
    input.on('compositionend.verifMetadata', function () {
      composing = false;
      scheduleUpdate();
    });
    input.on('keydown.verifMetadata', function (event) {
      if (event.key !== 'Enter' || composing ||
          (event.originalEvent && event.originalEvent.isComposing)) return;
      event.preventDefault();
      cancelMetadataUpdate(el);
      if (dataAvailable) callback(false);
    });
    input.on('change.verifMetadata', function (event) {
      // Native change on field exit must not shorten the pause. Shiny's
      // synthetic change after updateTextInput still applies defaults at once.
      if (event.originalEvent) return;
      cancelMetadataUpdate(el);
      callback(false);
    });
  };
  metadataBinding.receiveMessage = function (el, data) {
    cancelMetadataUpdate(el);
    return textBinding.receiveMessage.call(this, el, data);
  };
  metadataBinding.unsubscribe = function (el) {
    cancelMetadataUpdate(el);
    window.jQuery(el).off('.verifMetadata');
  };
  Shiny.inputBindings.register(metadataBinding, 'VeRIf.metadata', 10);

  function isAnalysisTab(link) {
    return link.matches('#analysis_tab > li > a') &&
      ['Input', 'About'].indexOf(link.getAttribute('data-value')) === -1;
  }

  function isLocked(link) {
    return (!dataAvailable && (isAnalysisTab(link) || link.matches('#results_tab > li > a'))) ||
      (!downloadsAvailable && downloadIds.indexOf(link.id) !== -1);
  }

  function syncDownloads() {
    downloadIds.forEach(function (id) {
      var link = document.getElementById(id);
      if (!link) return;
      var url = link.getAttribute('href');
      if (url && url !== '#') downloadUrls[id] = url;
      if (!downloadsAvailable) {
        if (url !== null) link.removeAttribute('href');
      } else if (!url && downloadUrls[id]) {
        link.setAttribute('href', downloadUrls[id]);
      }
      link.classList.toggle('disabled', !downloadsAvailable);
      link.setAttribute('aria-disabled', String(!downloadsAvailable));
      link.setAttribute('tabindex', downloadsAvailable ? '0' : '-1');
      link.title = downloadsAvailable ? '' : 'Available after a valid reference interval has been calculated.';
    });
  }

  function syncAvailability() {
    document.body.classList.toggle('verif-data-ready', dataAvailable);
    if (!dataAvailable) cancelMetadataUpdates();
    var sidebar = document.getElementById('analysis_sidebar_controls');
    if (sidebar) {
      sidebar.disabled = !dataAvailable;
      sidebar.setAttribute('aria-disabled', String(!dataAvailable));
      if (dataAvailable) {
        sidebar.removeAttribute('inert');
        sidebar.removeAttribute('title');
      } else {
        sidebar.setAttribute('inert', '');
        sidebar.title = 'Load data in the Input tab first.';
      }
    }
    document.querySelectorAll('#analysis_tab > li > a, #results_tab > li > a').forEach(function (link) {
      var locked = isLocked(link);
      link.parentElement.classList.toggle('disabled', locked);
      link.setAttribute('aria-disabled', String(locked));
      if (locked) {
        link.setAttribute('tabindex', '-1');
        link.title = 'Load data in the Input tab first.';
      } else {
        link.removeAttribute('tabindex');
        link.removeAttribute('title');
      }
    });
    syncDownloads();
    var hint = document.getElementById('downloads_unavailable');
    if (hint) hint.hidden = downloadsAvailable;
    if (!dataAvailable) {
      var active = document.querySelector('#analysis_tab > li.active > a');
      if (active && isAnalysisTab(active)) {
        window.jQuery('#analysis_tab > li > a[data-value="Input"]').tab('show');
      }
    }
  }

  // Capture events before Bootstrap or Shiny can follow a disabled link.
  ['click', 'auxclick', 'keydown'].forEach(function (eventName) {
    document.addEventListener(eventName, function (event) {
      var link = event.target.closest('a');
      if (link && isLocked(link) &&
          (eventName !== 'keydown' || event.key === 'Enter' || event.key === ' ')) {
        event.preventDefault();
        event.stopImmediatePropagation();
      }
    }, true);
  });

  window.jQuery(function () {
    syncAvailability();
    window.jQuery(document).on('change.verifMetadataContext',
      '#parameter, #dataset_file1, #show_table, #excel_sheet, ' +
      '#upload_age_column, #upload_sex_column, #upload_category_column, ' +
      '#upload_female_value, #upload_male_value', cancelMetadataUpdates);
    window.jQuery(document).on('click.verifMetadataContext',
      '#load_demo, #reset, #submit', cancelMetadataUpdates);
    window.jQuery('#analysis_tab, #results_tab').on('show.bs.tab', 'a', function (event) {
      if (isLocked(this)) event.preventDefault();
    });
    // Shiny supplies download URLs asynchronously; keep them inert until ready.
    var observer = new MutationObserver(syncDownloads);
    downloadIds.forEach(function (id) {
      var link = document.getElementById(id);
      if (link) observer.observe(link, { attributes: true, attributeFilter: ['href'] });
    });
  });

  Shiny.addCustomMessageHandler('setDataAvailability', function (message) {
    dataAvailable = message.dataAvailable === true;
    downloadsAvailable = dataAvailable && message.downloadsAvailable === true;
    syncAvailability();
  });
}());

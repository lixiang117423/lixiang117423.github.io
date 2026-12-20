/* Apple HIG Theme Client Controller (Zero External Dependencies) */
(function () {
  'use strict';

  var STORAGE_KEY = 'hig-theme-preference';
  var rootEl = document.documentElement;
  var darkMql = window.matchMedia('(prefers-color-scheme: dark)');

  function isDarkActive() {
    var mode = rootEl.getAttribute('data-theme');
    if (mode === 'dark') return true;
    if (mode === 'light') return false;
    return darkMql.matches;
  }

  function applyTheme(mode, persist) {
    var normalized = (mode === 'light' || mode === 'dark') ? mode : 'auto';
    if (normalized === 'auto') {
      rootEl.removeAttribute('data-theme');
    } else {
      rootEl.setAttribute('data-theme', normalized);
    }
    if (persist) {
      try { localStorage.setItem(STORAGE_KEY, normalized); } catch (_) {}
    }
    document.querySelectorAll('[data-theme-set]').forEach(function (btn) {
      var active = btn.getAttribute('data-theme-set') === normalized;
      btn.classList.toggle('is-active', active);
      btn.setAttribute('aria-pressed', active ? 'true' : 'false');
    });
    var navToggle = document.getElementById('hig-nav-theme-btn');
    if (navToggle) {
      var labelMap = { auto: '外观：跟随系统（点击切换）', light: '外观：浅色模式（点击切换）', dark: '外观：深色模式（点击切换）' };
      navToggle.setAttribute('aria-label', labelMap[normalized]);
      navToggle.setAttribute('title', labelMap[normalized]);
      navToggle.setAttribute('data-mode', normalized);
    }
    window.dispatchEvent(new CustomEvent('hig:themechange', { detail: { mode: normalized, dark: isDarkActive() } }));
  }

  function initThemeControls() {
    var saved = 'auto';
    try { saved = localStorage.getItem(STORAGE_KEY) || 'auto'; } catch (_) {}
    applyTheme(saved, false);

    document.querySelectorAll('[data-theme-set]').forEach(function (btn) {
      btn.addEventListener('click', function () {
        applyTheme(btn.getAttribute('data-theme-set'), true);
      });
    });

    var navToggle = document.getElementById('hig-nav-theme-btn');
    if (navToggle) {
      navToggle.addEventListener('click', function () {
        var cur = navToggle.getAttribute('data-mode') || 'auto';
        var next = cur === 'auto' ? (darkMql.matches ? 'light' : 'dark') : (cur === 'dark' ? 'light' : 'auto');
        applyTheme(next, true);
      });
    }

    if (typeof darkMql.addEventListener === 'function') {
      darkMql.addEventListener('change', function () {
        if (!rootEl.getAttribute('data-theme')) {
          window.dispatchEvent(new CustomEvent('hig:themechange', { detail: { mode: 'auto', dark: isDarkActive() } }));
        }
      });
    }
  }

  /* Toast */
  var toastTimer = null;
  function showToast(message) {
    var toast = document.getElementById('hig-toast');
    if (!toast) return;
    toast.textContent = message;
    toast.classList.add('is-show');
    clearTimeout(toastTimer);
    toastTimer = setTimeout(function () {
      toast.classList.remove('is-show');
    }, 1800);
  }

  /* Reading Progress Bar & Back-to-Top */
  function initScrollHelpers() {
    var progressBar = document.getElementById('hig-read-progress-bar');
    var backTopBtn = document.getElementById('hig-back-top');
    var ticking = false;

    function update() {
      ticking = false;
      var scrollTop = window.scrollY || document.documentElement.scrollTop;
      var docHeight = document.documentElement.scrollHeight - window.innerHeight;
      if (progressBar && docHeight > 0) {
        var pct = Math.min(100, Math.max(0, (scrollTop / docHeight) * 100));
        progressBar.style.width = pct.toFixed(2) + '%';
      }
      if (backTopBtn) {
        backTopBtn.classList.toggle('is-visible', scrollTop > 420);
      }
    }

    window.addEventListener('scroll', function () {
      if (!ticking) {
        ticking = true;
        window.requestAnimationFrame(update);
      }
    }, { passive: true });

    if (backTopBtn) {
      backTopBtn.addEventListener('click', function () {
        window.scrollTo({ top: 0, behavior: 'smooth' });
      });
    }
    update();
  }

  /* Mobile Navigation Sheet */
  function initMobileSheet() {
    var menuBtn = document.getElementById('hig-mobile-menu-btn');
    var sheet = document.getElementById('hig-mobile-sheet');
    var backdrop = document.getElementById('hig-mobile-sheet-backdrop');
    if (!menuBtn || !sheet || !backdrop) return;

    function setOpen(open) {
      sheet.classList.toggle('is-open', open);
      backdrop.classList.toggle('is-open', open);
      menuBtn.setAttribute('aria-expanded', open ? 'true' : 'false');
      menuBtn.setAttribute('aria-label', open ? '关闭导航菜单' : '打开导航菜单');
      sheet.setAttribute('aria-hidden', open ? 'false' : 'true');
    }

    menuBtn.addEventListener('click', function () {
      setOpen(!sheet.classList.contains('is-open'));
    });
    backdrop.addEventListener('click', function () { setOpen(false); });
    document.addEventListener('keydown', function (e) {
      if (e.key === 'Escape' && sheet.classList.contains('is-open')) setOpen(false);
    });
  }

  /* Spotlight Search Modal (Cmd+K / Ctrl+K) */
  function initSpotlight() {
    var modal = document.getElementById('hig-spotlight');
    var input = document.getElementById('hig-spotlight-input');
    var resultsEl = document.getElementById('hig-spotlight-results');
    var countEl = document.getElementById('hig-spotlight-count');
    if (!modal || !input || !resultsEl) return;

    var searchData = null;
    var loadingPromise = null;
    var selectedIdx = -1;

    function escapeHtml(s) {
      return String(s || '')
        .replace(/&/g, '&amp;')
        .replace(/</g, '&lt;')
        .replace(/>/g, '&gt;')
        .replace(/"/g, '&quot;');
    }

    function highlightText(text, terms) {
      var safe = escapeHtml(text);
      terms.forEach(function (term) {
        if (!term) return;
        var re = new RegExp('(' + term.replace(/[.*+?^${}()|[\]\\]/g, '\\$&') + ')', 'gi');
        safe = safe.replace(re, '<mark>$1</mark>');
      });
      return safe;
    }

    function loadIndex() {
      if (searchData) return Promise.resolve(searchData);
      if (loadingPromise) return loadingPromise;

      resultsEl.innerHTML = '<div class="hig-spotlight-hint">正在加载站内文章索引…</div>';
      var rootPath = document.documentElement.getAttribute('data-root') || '/';
      var jsonUrl = rootPath.replace(/\/?$/, '/') + 'search-index.json';
      var xmlUrl = rootPath.replace(/\/?$/, '/') + 'search.xml';

      loadingPromise = fetch(jsonUrl)
        .then(function (r) {
          if (!r.ok) throw new Error('JSON index unavailable');
          return r.json();
        })
        .catch(function () {
          return fetch(xmlUrl)
            .then(function (r) { return r.text(); })
            .then(function (xmlStr) {
              var doc = new DOMParser().parseFromString(xmlStr, 'text/xml');
              return Array.from(doc.querySelectorAll('entry')).map(function (entry) {
                var get = function (sel) {
                  var el = entry.querySelector(sel);
                  return el ? el.textContent.trim() : '';
                };
                return {
                  title: get('title'),
                  url: get('url'),
                  date: '',
                  categories: Array.from(entry.querySelectorAll('category')).map(function (c) { return c.textContent.trim(); }),
                  tags: Array.from(entry.querySelectorAll('tag')).map(function (t) { return t.textContent.trim(); }),
                  excerpt: get('content').replace(/<[^>]+>/g, ' ').replace(/\s+/g, ' ').slice(0, 180),
                  text: get('content').replace(/<[^>]+>/g, ' ').replace(/\s+/g, ' ').slice(0, 600)
                };
              });
            });
        })
        .then(function (items) {
          searchData = Array.isArray(items) ? items : [];
          return searchData;
        })
        .catch(function () {
          searchData = [];
          resultsEl.innerHTML = '<div class="hig-spotlight-hint">索引加载失败，请刷新页面重试。</div>';
          return searchData;
        });

      return loadingPromise;
    }

    function renderItems(items, terms, headingLabel) {
      selectedIdx = items.length > 0 ? 0 : -1;
      if (countEl) {
        countEl.textContent = items.length ? ('显示 ' + items.length + ' 条结果') : '无匹配结果';
      }
      if (!items.length) {
        resultsEl.innerHTML = '<div class="hig-spotlight-hint">没有找到相关文章，试试更短的关键词或英文工具名。</div>';
        return;
      }

      var html = headingLabel ? '<div class="hig-spotlight-section">' + escapeHtml(headingLabel) + '</div>' : '';
      items.forEach(function (item, idx) {
        var metaParts = [];
        if (item.date) metaParts.push(escapeHtml(item.date));
        if (item.categories && item.categories.length) metaParts.push(escapeHtml(item.categories[0]));
        html += '<a class="hig-spotlight-item' + (idx === 0 ? ' is-selected' : '') + '" href="' + escapeHtml(item.url) + '" role="option">' +
          '<div class="hig-spotlight-item-title">' + highlightText(item.title, terms) + '</div>' +
          (metaParts.length ? '<div class="hig-spotlight-item-meta tabular-nums">' + metaParts.join(' · ') + '</div>' : '') +
          (item.excerpt ? '<div class="hig-spotlight-item-excerpt">' + highlightText(item.excerpt, terms) + '</div>' : '') +
          '</a>';
      });
      resultsEl.innerHTML = html;
    }

    function runSearch() {
      if (!searchData) return;
      var q = input.value.trim();
      if (!q) {
        renderItems(searchData.slice(0, 8), [], '最近更新');
        return;
      }
      var terms = q.toLowerCase().split(/\s+/).filter(Boolean);
      var scored = [];
      searchData.forEach(function (item) {
        var titleL = (item.title || '').toLowerCase();
        var catL = (item.categories || []).join(' ').toLowerCase();
        var tagL = (item.tags || []).join(' ').toLowerCase();
        var bodyL = ((item.excerpt || '') + ' ' + (item.text || '')).toLowerCase();

        var score = 0;
        var allMatch = true;
        for (var i = 0; i < terms.length; i++) {
          var t = terms[i];
          var hit = false;
          if (titleL.includes(t)) { score += 10; hit = true; }
          if (catL.includes(t) || tagL.includes(t)) { score += 5; hit = true; }
          if (bodyL.includes(t)) { score += 2; hit = true; }
          if (!hit) { allMatch = false; break; }
        }
        if (allMatch && score > 0) {
          scored.push({ item: item, score: score });
        }
      });
      scored.sort(function (a, b) { return b.score - a.score; });
      renderItems(scored.slice(0, 24).map(function (x) { return x.item; }), terms, '匹配文章');
    }

    function openSpotlight() {
      modal.classList.add('is-open');
      modal.setAttribute('aria-hidden', 'false');
      document.body.classList.add('hig-modal-open');
      loadIndex().then(runSearch);
      setTimeout(function () { input.focus(); input.select(); }, 30);
    }

    function closeSpotlight() {
      modal.classList.remove('is-open');
      modal.setAttribute('aria-hidden', 'true');
      document.body.classList.remove('hig-modal-open');
    }

    document.querySelectorAll('[data-open-spotlight]').forEach(function (btn) {
      btn.addEventListener('click', openSpotlight);
    });
    modal.addEventListener('click', function (e) {
      if (e.target === modal) closeSpotlight();
    });
    var closeBtn = document.getElementById('hig-spotlight-close');
    if (closeBtn) closeBtn.addEventListener('click', closeSpotlight);

    input.addEventListener('input', runSearch);
    input.addEventListener('keydown', function (e) {
      var links = resultsEl.querySelectorAll('.hig-spotlight-item');
      if (!links.length) return;
      if (e.key === 'ArrowDown') {
        e.preventDefault();
        selectedIdx = (selectedIdx + 1) % links.length;
      } else if (e.key === 'ArrowUp') {
        e.preventDefault();
        selectedIdx = (selectedIdx - 1 + links.length) % links.length;
      } else if (e.key === 'Enter' && selectedIdx >= 0 && links[selectedIdx]) {
        e.preventDefault();
        window.location.href = links[selectedIdx].getAttribute('href');
        return;
      } else {
        return;
      }
      links.forEach(function (el, idx) {
        el.classList.toggle('is-selected', idx === selectedIdx);
      });
      if (links[selectedIdx]) {
        links[selectedIdx].scrollIntoView({ block: 'nearest' });
      }
    });

    document.addEventListener('keydown', function (e) {
      if ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === 'k') {
        e.preventDefault();
        if (modal.classList.contains('is-open')) closeSpotlight();
        else openSpotlight();
      } else if (e.key === 'Escape' && modal.classList.contains('is-open')) {
        closeSpotlight();
      }
    });
  }

  /* Code Copy Buttons */
  function initCodeCopy() {
    document.querySelectorAll('.hig-codeblock-copy').forEach(function (btn) {
      btn.addEventListener('click', function () {
        var block = btn.closest('.hig-codeblock');
        if (!block) return;
        var codeEl = block.querySelector('pre code') || block.querySelector('pre');
        if (!codeEl) return;
        var clone = codeEl.cloneNode(true);
        clone.querySelectorAll('.line-numbers-rows').forEach(function (n) { n.remove(); });
        var text = clone.textContent || '';

        var onDone = function () {
          var label = btn.querySelector('span');
          btn.classList.add('is-copied');
          if (label) label.textContent = '已复制';
          setTimeout(function () {
            btn.classList.remove('is-copied');
            if (label) label.textContent = '复制';
          }, 1800);
        };

        if (navigator.clipboard && navigator.clipboard.writeText) {
          navigator.clipboard.writeText(text).then(onDone).catch(fallbackCopy);
        } else {
          fallbackCopy();
        }

        function fallbackCopy() {
          var ta = document.createElement('textarea');
          ta.value = text;
          ta.style.position = 'fixed';
          ta.style.opacity = '0';
          document.body.appendChild(ta);
          ta.select();
          try { document.execCommand('copy'); onDone(); } catch (_) {}
          document.body.removeChild(ta);
        }
      });
    });
  }

  /* TOC Scrollspy & Heading Anchor Copy */
  function initTocAndAnchors() {
    var tocNav = document.querySelector('.hig-toc-aside .hig-toc-nav');
    if (tocNav) {
      var tocLinks = Array.from(tocNav.querySelectorAll('a[href^="#"]'));
      var targets = tocLinks.map(function (a) {
        var raw = a.getAttribute('href').slice(1);
        var decoded = raw;
        try { decoded = decodeURIComponent(raw); } catch (_) {}
        return { link: a, el: document.getElementById(decoded) || document.getElementById(raw) };
      }).filter(function (x) { return Boolean(x.el); });

      if (targets.length) {
        var setActive = function (activeLink) {
          tocLinks.forEach(function (a) { a.classList.toggle('is-active', a === activeLink); });
        };
        var onScroll = function () {
          var y = window.scrollY + 115;
          var current = targets[0];
          for (var i = 0; i < targets.length; i++) {
            if (targets[i].el.offsetTop <= y) current = targets[i];
            else break;
          }
          setActive(current.link);
        };
        window.addEventListener('scroll', onScroll, { passive: true });
        onScroll();
      } else if (tocLinks.length) {
        tocLinks[0].classList.add('is-active');
      }
    }

    document.querySelectorAll('.hig-prose .header-anchor').forEach(function (anchor) {
      anchor.addEventListener('click', function () {
        var url = window.location.origin + window.location.pathname + anchor.getAttribute('href');
        if (navigator.clipboard && navigator.clipboard.writeText) {
          navigator.clipboard.writeText(url).then(function () {
            showToast('已复制段落链接');
          }).catch(function () {});
        }
      });
    });
  }

  /* Image Lightbox & Broken Cover Graceful Fallback */
  function initImagesAndLightbox() {
    document.querySelectorAll('.hig-card-cover-img').forEach(function (img) {
      img.addEventListener('error', function () {
        var wrap = img.closest('.hig-card-cover-link');
        var card = img.closest('.hig-post-card');
        if (wrap) wrap.style.display = 'none';
        if (card) card.classList.remove('has-cover');
      });
    });

    var lightbox = document.getElementById('hig-lightbox');
    var lbImg = document.getElementById('hig-lightbox-img');
    var lbCap = document.getElementById('hig-lightbox-caption');
    var lbClose = document.getElementById('hig-lightbox-close');
    if (!lightbox || !lbImg) return;

    function closeLb() {
      lightbox.classList.remove('is-open');
      lightbox.setAttribute('aria-hidden', 'true');
      document.body.classList.remove('hig-modal-open');
    }

    document.querySelectorAll('.hig-prose img:not(.github-emoji)').forEach(function (img) {
      img.addEventListener('click', function () {
        if (!img.complete || img.naturalWidth === 0) return;
        lbImg.src = img.currentSrc || img.src;
        lbImg.alt = img.alt || '';
        if (lbCap) lbCap.textContent = img.alt || '';
        lightbox.classList.add('is-open');
        lightbox.setAttribute('aria-hidden', 'false');
        document.body.classList.add('hig-modal-open');
      });
    });

    if (lbClose) lbClose.addEventListener('click', closeLb);
    lightbox.addEventListener('click', function (e) {
      if (e.target === lightbox) closeLb();
    });
    document.addEventListener('keydown', function (e) {
      if (e.key === 'Escape' && lightbox.classList.contains('is-open')) closeLb();
    });
  }

  /* Tag Cloud Instant Filter */
  function initTagFilter() {
    var input = document.getElementById('hig-tag-filter');
    if (!input) return;
    var pills = Array.from(document.querySelectorAll('[data-tag-name]'));
    var status = document.getElementById('hig-tag-filter-status');

    input.addEventListener('input', function () {
      var q = input.value.trim().toLowerCase();
      var visible = 0;
      pills.forEach(function (el) {
        var name = (el.getAttribute('data-tag-name') || '').toLowerCase();
        var show = !q || name.includes(q);
        el.style.display = show ? '' : 'none';
        if (show) visible++;
      });
      if (status) {
        status.textContent = q ? ('匹配 ' + visible + ' 个标签') : ('共 ' + pills.length + ' 个标签');
      }
    });
  }

  /* Theme-Aware Mermaid Rendering */
  function renderMermaidDiagrams() {
    if (typeof window.mermaid === 'undefined') return;
    var blocks = document.querySelectorAll('.hig-mermaid[data-mermaid-source]');
    if (!blocks.length) return;

    var dark = isDarkActive();
    window.mermaid.initialize({
      startOnLoad: false,
      theme: dark ? 'dark' : 'default',
      fontFamily: '-apple-system, BlinkMacSystemFont, "SF Pro Text", "PingFang SC", sans-serif',
      securityLevel: 'loose'
    });

    blocks.forEach(function (wrap, idx) {
      var src = '';
      try { src = decodeURIComponent(wrap.getAttribute('data-mermaid-source') || ''); } catch (_) {}
      if (!src) return;
      var id = 'hig-mmd-' + idx + '-' + Date.now();
      if (typeof window.mermaid.render === 'function') {
        Promise.resolve(window.mermaid.render(id, src))
          .then(function (res) {
            wrap.innerHTML = typeof res === 'string' ? res : res.svg;
          })
          .catch(function () {
            var pre = document.createElement('pre');
            pre.className = 'mermaid';
            pre.textContent = src;
            wrap.innerHTML = '';
            wrap.appendChild(pre);
          });
      }
    });
  }

  document.addEventListener('DOMContentLoaded', function () {
    initThemeControls();
    initScrollHelpers();
    initMobileSheet();
    initSpotlight();
    initCodeCopy();
    initTocAndAnchors();
    initImagesAndLightbox();
    initTagFilter();
    renderMermaidDiagrams();
    window.addEventListener('hig:themechange', renderMermaidDiagrams);
  });

  window.__higRenderMermaid = renderMermaidDiagrams;
})();

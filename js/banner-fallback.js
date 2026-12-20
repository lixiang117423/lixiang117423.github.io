/* 必应 banner 加载失败或超时（10s）时回退到本地图 */
(function () {
  function apply_fallback(banner) {
    banner.style.background = "url('/img/banner.svg') no-repeat center center";
    banner.style.backgroundSize = "cover";
  }

  document.addEventListener("DOMContentLoaded", function () {
    var banner = document.getElementById("banner");
    if (!banner) return;

    var match = getComputedStyle(banner).backgroundImage.match(/url\(["']?([^"')]+)["']?\)/);
    if (!match) return;

    var timer = setTimeout(function () { apply_fallback(banner); }, 10000);
    var probe = new Image();
    probe.onload = function () { clearTimeout(timer); };
    probe.onerror = function () { clearTimeout(timer); apply_fallback(banner); };
    probe.src = match[1];
  });
})();

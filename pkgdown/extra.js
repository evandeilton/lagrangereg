// lagrangedist is only on GitHub, so its automatic links to rdrr.io have no page:
// point them to the source repository
document.addEventListener("DOMContentLoaded", function () {
  document.querySelectorAll('a[href^="https://rdrr.io/pkg/lagrangedist/"]').forEach(function (a) {
    a.href = "https://github.com/evandeilton/lagrangedist";
  });
});
